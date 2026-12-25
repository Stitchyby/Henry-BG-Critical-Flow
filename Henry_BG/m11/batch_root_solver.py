"""Vectorized pressure-grid search and first-valid-root selection."""
from __future__ import annotations
from functools import lru_cache
import math
from typing import Literal
import numpy as np
from .fitting_model import FittingSolver
from scipy.optimize import brentq, least_squares, minimize_scalar
from .correction_model import base
from .seg_model import CaseInput, RootInventory, Trial
from .root_policy import merge_root_candidates, residual_norm
from .inlet_feasible_search import search_feasible_inlet,ROOT_SEARCH_VERSION
nucleation_onset_pressure = base.nucleation_onset_pressure
darcy_friction_factor = base.S2A.darcy_friction_factor

class BatchRootSolver(FittingSolver):
    stop_after_first_internal = False
    stop_after_first_inlet = False

    def select_inventory(self, case, inventory, *, variant):
        if inventory.warning.startswith("FIRST_VALID_INLET;"):
            trial = inventory.inlet_clamped[0]
            return base.SolveResult("OK_INLET_FLASH_BOUNDARY",
                "ROOT_SELECTION=FIRST_VALID_INLET; INTERNAL_SEARCH_COMPLETED; "
                "UNIQUENESS_NOT_CHECKED; REMAINING_INLET_SEARCH_SKIPPED; "
                "OUTLET_NOT_EVALUATED", variant, trial,
                residual_norm(case, trial), inventory.evaluations)
        if inventory.warning.startswith("FIRST_VALID_INTERNAL;"):
            trial = inventory.internal[0]
            return base.SolveResult("OK_INTERNAL_FLASH",
                "ROOT_SELECTION=FIRST_VALID_INTERNAL; UNIQUENESS_NOT_CHECKED; "
                "REMAINING_SEARCH_SKIPPED; OUTLET_NOT_EVALUATED", variant, trial,
                residual_norm(case, trial), inventory.evaluations)
        return super().select_inventory(case, inventory, variant=variant)

    @lru_cache(maxsize=4)
    def _pressure_arrays(self, pressures, entropy):
        rows = [self._pressure_state(Pc, entropy) for Pc in pressures]
        return tuple(np.asarray([row[index] if row is not None else math.nan for row in rows])
                     for index in (1,2,3,4)), np.asarray([row[0].vg if row is not None else math.nan for row in rows])

    def pressure_grid_residuals(self, case, G, pressures, liquid0, mu0):
        friction, q, onset, raw, used, development = self._development_state(case, G, mu0, liquid0.v)
        if used >= case.L_channel:
            return np.full(len(pressures), math.nan)
        try:
            start, rho_n = base.time_reference(case, q, friction, used)
        except (ValueError, OverflowError, ZeroDivisionError):
            # The outer G search can overshoot the admissible pressure domain.
            return np.full(len(pressures), math.nan)
        (_, coefficient, long_quality, derivative), vapor_volume = self._pressure_arrays(tuple(map(float, pressures)), liquid0.s)
        factor = base.length_factor(development, case.D) if self.closure.length else 1.0
        phi = base.rational_phi(rho_n * development / G, self.tau_star_s, self.p)
        quality = (factor * long_quality) * (phi if self.closure.quality_time else 1.0)
        response = coefficient * (phi if self.closure.response_time else 1.0)
        denominator = quality*vapor_volume/pressures-(vapor_volume-liquid0.v)*response*derivative
        with np.errstate(invalid='ignore', divide='ignore'):
            return np.where(pressures < start, np.log(G*G*denominator), np.nan)

    def enumerate_roots(
        self,
        case: CaseInput,
        *,
        G_initial: float,
        Pc_initial: float,
        variant: Literal["ZU_Q", "SEG_FRICTION", "SEG"],
        grid_scale: int = 1,
    ) -> RootInventory:
        """Search branches; optionally return the first validated internal root."""
        if grid_scale not in (1, 2):
            raise ValueError("grid_scale must be 1 or 2")
        self.inlet_supplement_info={"version":ROOT_SEARCH_VERSION,"status":"NOT_NEEDED"}
        self.root_merge_audit=[]
        self.first_internal_stage=None
        self.first_inlet_stage=None
        lower_pc = max(case.Pb * 1.000001, 701.0)
        upper_pc = min(case.P0 * 0.999999, nucleation_onset_pressure(case.T0) * 0.999999)
        if lower_pc >= upper_pc:
            return RootInventory((), (), self.solve_no_internal_flash(case, variant=variant),
                                 0, "NO_ADMISSIBLE_INTERNAL_PRESSURE_INTERVAL")

        liquid0, _, mu0, _ = self._upstream(case)
        Pn = nucleation_onset_pressure(case.T0)
        delta_p_onset = case.P0 - Pn
        # Search the complete admissible pressure interval at every outer point.
        # This is a numerical bracket inventory, not a proof against tangent roots.
        pc_grid = np.unique(np.concatenate((
            np.exp(np.linspace(math.log(lower_pc), math.log(upper_pc), 48 * grid_scale)),
            np.exp(np.linspace(math.log(lower_pc), math.log(upper_pc), 18)),
        )))
        evaluation_count = 0
        near_zero_checks = 0
        local_candidates: list[Trial] = []
        pending_inlet = None
        internal_search_complete = False

        def valid_inlet(trial):
            if trial.l_n_raw > 0.0:
                return False
            try:
                norm=residual_norm(case, trial)
                return math.isfinite(norm) and norm <= 2e-6
            except (ValueError, OverflowError, ZeroDivisionError):
                return False

        def first_inlet(trial, stage):
            if not self.stop_after_first_inlet or not internal_search_complete:
                return None
            # An explicitly requested full internal audit can have retained
            # internal candidates. Do not let an inlet return override them.
            if any(0.0 < r.l_n_raw < case.L_channel and
                   math.isfinite(residual_norm(case,r)) and
                   residual_norm(case,r) <= 2e-6 for r in roots):
                return None
            if not valid_inlet(trial):
                return None
            self.first_inlet_stage=stage
            skipped=base.SolveResult("NOT_EVALUATED", "SKIPPED_AFTER_VALID_INLET_ROOT",
                                     variant, None, None, 0)
            return RootInventory((), (trial,), skipped, evaluation_count,
                "FIRST_VALID_INLET; UNIQUENESS_NOT_CHECKED; STAGE="+stage,
                near_zero_checks, len(local_candidates))

        def first_internal(trial, stage):
            if not self.stop_after_first_internal:
                return None
            if not 0.0 < trial.l_n_raw < case.L_channel:
                return None
            try:
                norm = residual_norm(case, trial)
            except (ValueError, OverflowError, ZeroDivisionError):
                return None
            if not math.isfinite(norm) or norm > 2e-6:
                return None
            self.first_internal_stage=stage
            # This placeholder means not evaluated, not physically unavailable.
            skipped=base.SolveResult("NOT_EVALUATED", "SKIPPED_AFTER_VALID_INTERNAL_ROOT",
                                     variant, None, None, 0)
            return RootInventory((trial,), (), skipped, evaluation_count,
                "FIRST_VALID_INTERNAL; UNIQUENESS_NOT_CHECKED; STAGE="+stage,
                near_zero_checks, len(local_candidates))

        def local_residual(y):
            G, Pc = float(math.exp(y[0])), float(math.exp(y[1]))
            try:
                trial = self.trial(case, G, Pc, variant=variant)
                return np.asarray([math.log(G*G*trial.Acrit),
                                   trial.pressure_residual/case.P0])
            except Exception:
                return np.asarray([5.0, 5.0])

        fast_starts = ((G_initial, Pc_initial),
                       (50000., lower_pc+.70*(upper_pc-lower_pc)),
                       (30000., lower_pc+.82*(upper_pc-lower_pc)),
                       (50000., lower_pc+.70*(upper_pc-lower_pc)),
                       (80000., lower_pc+.58*(upper_pc-lower_pc)),
                       (120000., lower_pc+.90*(upper_pc-lower_pc)))
        for g0, pc0 in fast_starts:
            x0 = np.asarray([math.log(min(max(g0, 100.), 3e5)),
                             math.log(min(max(pc0, lower_pc*1.000001), upper_pc*.999999))])
            fit = least_squares(local_residual, x0,
                                bounds=(np.log([100., lower_pc]), np.log([3e5, upper_pc])),
                                ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=100)
            if np.linalg.norm(local_residual(fit.x), ord=np.inf) < 2e-6:
                try:
                    candidate=self.trial(case, math.exp(fit.x[0]),
                                         math.exp(fit.x[1]), variant=variant)
                    if self.stop_after_first_inlet and candidate.l_n_raw <= 0.0:
                        if pending_inlet is None and valid_inlet(candidate):
                            pending_inlet=(candidate,"MULTISTART_LEAST_SQUARES")
                            local_candidates.append(candidate)
                        # Continue shared starts for possible internal roots;
                        # do not retain additional inlet roots.
                    else:
                        local_candidates.append(candidate)
                    early=first_internal(candidate, "MULTISTART_LEAST_SQUARES")
                    if early is not None:
                        return early
                except Exception:
                    pass

        def tangent_candidates(samples, residual, *, threshold: float, acceptance: float):
            """Probe local |residual| minima, including same-sign near-zero valleys."""
            nonlocal near_zero_checks
            found = []
            for left, middle, right in zip(samples[:-2], samples[1:-1], samples[2:]):
                if left is None or middle is None or right is None:
                    continue
                xa, fa = left
                xm, fm = middle
                xb, fb = right
                if abs(fm) > threshold or abs(fm) > min(abs(fa), abs(fb)):
                    continue
                near_zero_checks += 1
                try:
                    fit = minimize_scalar(lambda x: abs(residual(float(x))),
                                          bounds=(xa, xb), method="bounded",
                                          options={"xatol": max(1e-12, (xb-xa)*1e-9)})
                    if fit.success and fit.fun < acceptance:
                        found.append(float(fit.x))
                except Exception:
                    pass
            return found

        def inlet_friction(G: float) -> float:
            custom = getattr(self, "friction_factor", None)
            if callable(custom):
                return float(custom(case, G=G, mu=mu0))
            return float(
                darcy_friction_factor(G * case.D / mu0, case.epsilon / case.D)
            )

        def critical_pc_roots(G: float) -> list[float]:
            nonlocal evaluation_count

            def value(Pc: float) -> float:
                nonlocal evaluation_count
                evaluation_count += 1
                core = self._quality_and_critical(case, G, float(Pc), liquid0, mu0)
                return math.log(G * G * core["Acrit"])

            values = self.pressure_grid_residuals(case, G, pc_grid, liquid0, mu0)
            evaluation_count += len(pc_grid)
            samples = [(float(Pc), float(residual)) if math.isfinite(residual) else None
                       for Pc, residual in zip(pc_grid, values)]
            roots: list[float] = []
            for left, right in zip(samples[:-1], samples[1:]):
                if left is None or right is None:
                    continue
                Pa, fa = left
                Pb, fb = right
                if abs(fa) < 1e-10:
                    roots.append(Pa)
                elif fa * fb < 0.0:
                    roots.append(
                        float(brentq(value, Pa, Pb, xtol=1e-5, rtol=1e-11))
                    )
            roots.extend(tangent_candidates(samples, value, threshold=0.05, acceptance=1e-9))
            unique: list[float] = []
            for Pc in roots:
                if not any(abs(Pc / old - 1.0) < 2e-8 for old in unique):
                    unique.append(Pc)
            return unique

        def full_states(G: float) -> list[tuple[float, Trial]]:
            states: list[tuple[float, Trial]] = []
            for Pc in critical_pc_roots(G):
                try:
                    trial = self.trial(case, G, Pc, variant=variant)
                except Exception:
                    continue
                states.append((float(trial.pressure_residual / case.P0), trial))
            return states

        roots: list[Trial] = list(local_candidates)

        # Branch A: 0 < l_n < L.  The onset balance uniquely determines G
        # for every prescribed u=l_n/L, including Reynolds-dependent f_D.
        if delta_p_onset > 0.0:
            positive_cache: dict[float, list[tuple[float, Trial]]] = {}

            def positive_states(u: float) -> list[tuple[float, Trial]]:
                key = round(float(u), 12)
                if key in positive_cache:
                    return positive_cache[key]
                length = key * case.L_channel

                def onset_balance(G: float) -> float:
                    f_D = inlet_friction(G)
                    q = 0.5 * G * G * liquid0.v
                    return q * (
                        1.0 + case.K_entry + f_D * length / case.D
                    ) - delta_p_onset

                upper_G = 2.0e5
                while onset_balance(upper_G) < 0.0 and upper_G < 2.0e6:
                    upper_G *= 2.0
                try:
                    G = float(brentq(onset_balance, 1.0, upper_G, xtol=1e-8, rtol=1e-12))
                    states = full_states(G)
                except Exception:
                    states = []
                positive_cache[key] = states
                return states

            u_grid = np.unique(
                np.concatenate(
                    [
                        np.linspace(1e-7, 0.9999999, 81 * grid_scale),
                        np.linspace(1e-7, 0.9999999, 37),
                        np.geomspace(1e-7, 0.02, 12 * grid_scale),
                        np.geomspace(1e-7, 0.02, 8),
                        1.0 - np.geomspace(1e-7, 0.02, 12 * grid_scale),
                        1.0 - np.geomspace(1e-7, 0.02, 8),
                    ]
                )
            )
            samples: list[tuple[int, float, float]] = []
            for u in u_grid:
                for branch, (pressure, candidate) in enumerate(positive_states(float(u))):
                    early=first_internal(candidate, "INTERNAL_GRID")
                    if early is not None:
                        return early
                    samples.append((branch, float(u), pressure))
            for branch in sorted({item[0] for item in samples}):
                branch_samples = [item[1:] for item in samples if item[0] == branch]
                for (ua, fa), (ub, fb) in zip(branch_samples[:-1], branch_samples[1:]):
                    if ub - ua > 0.06:
                        continue
                    if abs(fa) < 2e-7:
                        candidate=positive_states(ua)[branch][1]
                        early=first_internal(candidate, "INTERNAL_NEAR_ZERO")
                        if early is not None:
                            return early
                        roots.append(candidate)
                    elif fa * fb < 0.0:
                        def pressure_at_u(u: float) -> float:
                            states = positive_states(u)
                            if branch >= len(states):
                                raise ValueError("critical-pressure branch disappeared")
                            return states[branch][0]

                        try:
                            u_root = float(
                                brentq(pressure_at_u, ua, ub, xtol=2e-10, rtol=2e-10)
                            )
                            candidate=positive_states(u_root)[branch][1]
                            early=first_internal(candidate, "INTERNAL_BRACKET_REFINEMENT")
                            if early is not None:
                                return early
                            roots.append(candidate)
                        except Exception:
                            continue
                def pressure_at_u(u: float) -> float:
                    states = positive_states(u)
                    if branch >= len(states):
                        raise ValueError("critical-pressure branch disappeared")
                    return states[branch][0]
                for u_root in tangent_candidates(branch_samples, pressure_at_u,
                                                  threshold=0.02, acceptance=2e-7):
                    candidate=positive_states(u_root)[branch][1]
                    early=first_internal(candidate, "INTERNAL_TANGENT_REFINEMENT")
                    if early is not None:
                        return early
                    roots.append(candidate)

        internal_search_complete=True
        if pending_inlet is not None:
            early=first_inlet(*pending_inlet)
            if early is not None:
                return early

        # Branch B: upstream/inlet flash with l_n_raw < 0 and l_n_used = 0.
        # Here G is not constrained by the l_n=0 equality, so scan it directly.
        if delta_p_onset > 0.0 and 1.0 + case.K_entry > 0.0:
            G_boundary = math.sqrt(
                2.0 * delta_p_onset / (liquid0.v * (1.0 + case.K_entry))
            )
            G_low = max(100.0, G_boundary * (1.0 + 1e-8))
        else:
            G_low = 100.0
        G_high = 2.0e6
        if G_low < G_high:
            inlet_cache: dict[float, list[tuple[float, Trial]]] = {}

            def inlet_states(log_G: float) -> list[tuple[float, Trial]]:
                key = round(float(log_G), 12)
                if key not in inlet_cache:
                    G = math.exp(key)
                    states = [
                        item for item in full_states(G)
                        if item[1].l_n_raw <= max(1e-10, 1e-8 * case.L_channel)
                    ]
                    inlet_cache[key] = states
                return inlet_cache[key]

            log_grid = np.unique(np.concatenate((
                np.linspace(math.log(G_low), math.log(G_high), 81 * grid_scale),
                np.linspace(math.log(G_low), math.log(min(G_high, 3e5)), 38),
            )))
            samples = []
            for log_G in log_grid:
                for branch, (pressure, candidate) in enumerate(inlet_states(float(log_G))):
                    early=first_inlet(candidate, "INLET_GRID")
                    if early is not None:
                        return early
                    samples.append((branch, float(log_G), pressure))
            for branch in sorted({item[0] for item in samples}):
                branch_samples = [item[1:] for item in samples if item[0] == branch]
                for (ga, fa), (gb, fb) in zip(branch_samples[:-1], branch_samples[1:]):
                    if gb - ga > 0.20:
                        continue
                    if abs(fa) < 2e-7:
                        candidate=inlet_states(ga)[branch][1]
                        early=first_inlet(candidate, "INLET_NEAR_ZERO")
                        if early is not None:
                            return early
                        roots.append(candidate)
                    elif fa * fb < 0.0:
                        def pressure_at_log_g(log_G: float) -> float:
                            states = inlet_states(log_G)
                            if branch >= len(states):
                                raise ValueError("critical-pressure branch disappeared")
                            return states[branch][0]

                        try:
                            log_root = float(
                                brentq(pressure_at_log_g, ga, gb, xtol=2e-10, rtol=2e-10)
                            )
                            candidate=inlet_states(log_root)[branch][1]
                            early=first_inlet(candidate, "INLET_BRACKET_REFINEMENT")
                            if early is not None:
                                return early
                            roots.append(candidate)
                        except Exception:
                            continue
                def pressure_at_log_g(log_G: float) -> float:
                    states = inlet_states(log_G)
                    if branch >= len(states):
                        raise ValueError("critical-pressure branch disappeared")
                    return states[branch][0]
                for log_root in tangent_candidates(branch_samples, pressure_at_log_g,
                                                    threshold=0.02, acceptance=2e-7):
                    candidate=inlet_states(log_root)[branch][1]
                    early=first_inlet(candidate, "INLET_TANGENT_REFINEMENT")
                    if early is not None:
                        return early
                    roots.append(candidate)

        accepted_roots: list[Trial] = []
        for trial in sorted(roots, key=lambda item: item.G, reverse=True):
            try:
                norm = max(abs(math.log(trial.G * trial.G * trial.Acrit)),
                           abs(trial.pressure_residual / case.P0))
            except (ValueError, ZeroDivisionError):
                continue
            if norm > 2e-6:
                continue
            accepted_roots.append(trial)

        unique_roots, self.root_merge_audit = merge_root_candidates(case, accepted_roots)
        if not unique_roots:
            added,self.inlet_supplement_info=search_feasible_inlet(self,case,variant=variant)
            unique_roots,extra_audit=merge_root_candidates(case,added)
            self.root_merge_audit.extend(extra_audit)
            evaluation_count+=self.inlet_supplement_info.get("residual_evaluations",0)

        for candidate in unique_roots:
            early=first_inlet(candidate, "FEASIBLE_INLET_SUPPLEMENT")
            if early is not None:
                return early

        internal = tuple(root for root in unique_roots if 0.0 < root.l_n_raw < case.L_channel)
        inlet = tuple(root for root in unique_roots if root.l_n_raw <= 0.0)
        outlet = self.solve_no_internal_flash(case, variant=variant)
        return RootInventory(internal, inlet, outlet, evaluation_count,
                             "BRACKET_AND_NEAR_ZERO_SCAN_NOT_COMPLETENESS_PROOF",
                             near_zero_checks, len(local_candidates))

