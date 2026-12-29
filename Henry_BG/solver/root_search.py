"""Vectorized pressure-grid search for admissible flashing solutions."""

from __future__ import annotations

import math
from dataclasses import replace

import numpy as np
from scipy.optimize import brentq, least_squares, minimize_scalar

from .bubble_growth import BubbleGrowthModel
from .hydraulics import (
    ForwardCase,
    SolveResult,
    Trial,
    nucleation_onset_pressure,
    residual_norm,
)
from .inlet_search import ROOT_SEARCH_VERSION, search_feasible_inlet


class HenryBGSolver(BubbleGrowthModel):
    """Solve the Henry-BG equations for internal or inlet flashing."""

    def _outlet_result(self, case, variant, evaluations, stage):
        outlet = self.solve_no_internal_flash(case, variant=variant)
        if outlet.status != "OK_NO_INTERNAL_FLASH" or outlet.trial is None:
            status = "FAILED_NO_PHYSICAL_BRANCH"
            warning = f"OUTLET_FAILED={outlet.warning}"
        else:
            status = (
                "OK_OUTLET_FLASH_FALLBACK"
                if case.Pb < nucleation_onset_pressure(case.T0)
                else "OK_SINGLE_PHASE_NO_FLASH_FALLBACK"
            )
            warning = (
                "ROOT_SELECTION=OUTLET_AFTER_NO_INTERNAL_OR_INLET; "
                "INTERNAL_ROOT_COUNT=0; INLET_ROOT_COUNT=0; OUTLET_AVAILABLE=True"
            )
        info = self.inlet_supplement_info
        if info["status"] != "NOT_NEEDED":
            warning += (
                f"; INLET_FEASIBLE_SEARCH={info['status']}; FINITE_SEARCH_NOT_COMPLETENESS_PROOF"
            )
        return SolveResult(
            status, warning, variant, outlet.trial, outlet.residual_norm, evaluations, stage
        )

    def solve(
        self,
        case: ForwardCase,
        *,
        G_initial: float,
        Pc_initial: float,
        variant: str,
        grid_scale: int = 1,
    ) -> SolveResult:
        """Check internal flashing, then inlet flashing, with a liquid fallback."""
        if grid_scale not in (1, 2):
            raise ValueError("grid_scale must be 1 or 2")
        self.inlet_supplement_info = {"version": ROOT_SEARCH_VERSION, "status": "NOT_NEEDED"}
        lower_pc = max(case.Pb * 1.000001, 701.0)
        upper_pc = min(case.P0 * 0.999999, nucleation_onset_pressure(case.T0) * 0.999999)
        if lower_pc >= upper_pc:
            return self._outlet_result(
                case, variant, 0, "NO_ADMISSIBLE_INTERNAL_PRESSURE_INTERVAL"
            )

        liquid0, _, mu0, _ = self._upstream(case)
        Pn = nucleation_onset_pressure(case.T0)
        delta_p_onset = case.P0 - Pn
        # Search the complete admissible pressure interval at every outer point.
        pc_grid = np.unique(
            np.concatenate(
                (
                    np.exp(np.linspace(math.log(lower_pc), math.log(upper_pc), 48 * grid_scale)),
                    np.exp(np.linspace(math.log(lower_pc), math.log(upper_pc), 18)),
                )
            )
        )
        evaluation_count = 0
        pending_inlet = None

        def accepted_result(trial, stage, *, internal):
            if internal:
                if not 0.0 < trial.l_n_raw < case.L_channel:
                    return None
                status = "OK_INTERNAL_FLASH"
                warning = "ROOT_SELECTION=VALID_INTERNAL"
            else:
                if trial.l_n_raw > 0.0:
                    return None
                status = "OK_INLET_FLASH_BOUNDARY"
                warning = "ROOT_SELECTION=VALID_INLET"
            try:
                norm = residual_norm(case, trial)
            except (ValueError, OverflowError, ZeroDivisionError):
                return None
            if not math.isfinite(norm) or norm > 2e-6:
                return None
            return SolveResult(status, warning, variant, trial, norm, evaluation_count, stage)

        def check_internal(trial, stage):
            return accepted_result(trial, stage, internal=True)

        def check_inlet(trial, stage):
            return accepted_result(trial, stage, internal=False)

        def local_residual(y):
            G, Pc = float(math.exp(y[0])), float(math.exp(y[1]))
            try:
                trial = self.trial(case, G, Pc, variant=variant)
                return np.asarray(
                    [math.log(G * G * trial.Acrit), trial.pressure_residual / case.P0]
                )
            except Exception:
                return np.asarray([5.0, 5.0])

        fast_starts = (
            (G_initial, Pc_initial),
            (50000.0, lower_pc + 0.70 * (upper_pc - lower_pc)),
            (30000.0, lower_pc + 0.82 * (upper_pc - lower_pc)),
            (50000.0, lower_pc + 0.70 * (upper_pc - lower_pc)),
            (80000.0, lower_pc + 0.58 * (upper_pc - lower_pc)),
            (120000.0, lower_pc + 0.90 * (upper_pc - lower_pc)),
        )
        for g0, pc0 in fast_starts:
            x0 = np.asarray(
                [
                    math.log(min(max(g0, 100.0), 3e5)),
                    math.log(min(max(pc0, lower_pc * 1.000001), upper_pc * 0.999999)),
                ]
            )
            fit = least_squares(
                local_residual,
                x0,
                bounds=(np.log([100.0, lower_pc]), np.log([3e5, upper_pc])),
                ftol=1e-11,
                xtol=1e-11,
                gtol=1e-11,
                max_nfev=100,
            )
            if np.linalg.norm(local_residual(fit.x), ord=np.inf) < 2e-6:
                try:
                    candidate = self.trial(
                        case, math.exp(fit.x[0]), math.exp(fit.x[1]), variant=variant
                    )
                    # Keep the inlet solution pending until the internal search is complete.
                    if candidate.l_n_raw <= 0.0:
                        if pending_inlet is None:
                            pending_inlet = check_inlet(candidate, "MULTISTART_LEAST_SQUARES")
                        continue
                    early = check_internal(candidate, "MULTISTART_LEAST_SQUARES")
                    if early is not None:
                        return early
                except Exception:
                    pass

        def tangent_candidates(samples, residual, *, threshold: float, acceptance: float):
            """Probe local |residual| minima, including same-sign near-zero valleys."""
            found = []
            for left, middle, right in zip(samples[:-2], samples[1:-1], samples[2:]):
                if left is None or middle is None or right is None:
                    continue
                xa, fa = left
                xm, fm = middle
                xb, fb = right
                if abs(fm) > threshold or abs(fm) > min(abs(fa), abs(fb)):
                    continue
                try:
                    fit = minimize_scalar(
                        lambda x: abs(residual(float(x))),
                        bounds=(xa, xb),
                        method="bounded",
                        options={"xatol": max(1e-12, (xb - xa) * 1e-9)},
                    )
                    if fit.success and fit.fun < acceptance:
                        found.append(float(fit.x))
                except Exception:
                    pass
            return found

        def inlet_friction(G: float) -> float:
            return float(self.friction_factor(case, G=G, mu=mu0))

        def critical_pc_roots(G: float) -> list[float]:
            nonlocal evaluation_count

            def value(Pc: float) -> float:
                nonlocal evaluation_count
                evaluation_count += 1
                core = self._quality_and_critical(case, G, float(Pc), liquid0, mu0)
                return math.log(G * G * core["Acrit"])

            values = self.pressure_grid_residuals(case, G, pc_grid, liquid0, mu0)
            evaluation_count += len(pc_grid)
            samples = [
                (float(Pc), float(residual)) if math.isfinite(residual) else None
                for Pc, residual in zip(pc_grid, values)
            ]
            # Pressure crossings at fixed G are intermediate points. Each must
            # still be tested against the independent pressure balance.
            roots: list[float] = []
            for left, right in zip(samples[:-1], samples[1:]):
                if left is None or right is None:
                    continue
                Pa, fa = left
                Pb, fb = right
                if abs(fa) < 1e-10:
                    roots.append(Pa)
                elif fa * fb < 0.0:
                    roots.append(float(brentq(value, Pa, Pb, xtol=1e-5, rtol=1e-11)))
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
                    return q * (1.0 + case.K_entry + f_D * length / case.D) - delta_p_onset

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
                    early = check_internal(candidate, "INTERNAL_GRID")
                    if early is not None:
                        return early
                    samples.append((branch, float(u), pressure))
            for branch in sorted({item[0] for item in samples}):
                branch_samples = [item[1:] for item in samples if item[0] == branch]
                for (ua, fa), (ub, fb) in zip(branch_samples[:-1], branch_samples[1:]):
                    if ub - ua > 0.06:
                        continue
                    if abs(fa) < 2e-7:
                        candidate = positive_states(ua)[branch][1]
                        early = check_internal(candidate, "INTERNAL_NEAR_ZERO")
                        if early is not None:
                            return early
                    elif fa * fb < 0.0:

                        def pressure_at_u(u: float) -> float:
                            states = positive_states(u)
                            if branch >= len(states):
                                raise ValueError("critical-pressure branch disappeared")
                            return states[branch][0]

                        try:
                            u_root = float(brentq(pressure_at_u, ua, ub, xtol=2e-10, rtol=2e-10))
                            candidate = positive_states(u_root)[branch][1]
                            early = check_internal(candidate, "INTERNAL_BRACKET_REFINEMENT")
                            if early is not None:
                                return early
                        except Exception:
                            continue

                def pressure_at_u(u: float) -> float:
                    states = positive_states(u)
                    if branch >= len(states):
                        raise ValueError("critical-pressure branch disappeared")
                    return states[branch][0]

                for u_root in tangent_candidates(
                    branch_samples, pressure_at_u, threshold=0.02, acceptance=2e-7
                ):
                    candidate = positive_states(u_root)[branch][1]
                    early = check_internal(candidate, "INTERNAL_TANGENT_REFINEMENT")
                    if early is not None:
                        return early

        if pending_inlet is not None:
            return replace(pending_inlet, nfev=evaluation_count)

        # Branch B: upstream/inlet flash with l_n_raw <= 0 and l_n_used = 0.
        # Here G is not constrained by the l_n=0 equality, so scan it directly.
        if delta_p_onset > 0.0 and 1.0 + case.K_entry > 0.0:
            G_boundary = math.sqrt(2.0 * delta_p_onset / (liquid0.v * (1.0 + case.K_entry)))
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
                        item
                        for item in full_states(G)
                        if item[1].l_n_raw <= max(1e-10, 1e-8 * case.L_channel)
                    ]
                    inlet_cache[key] = states
                return inlet_cache[key]

            log_grid = np.unique(
                np.concatenate(
                    (
                        np.linspace(math.log(G_low), math.log(G_high), 81 * grid_scale),
                        np.linspace(math.log(G_low), math.log(min(G_high, 3e5)), 38),
                    )
                )
            )
            samples = []
            for log_G in log_grid:
                for branch, (pressure, candidate) in enumerate(inlet_states(float(log_G))):
                    early = check_inlet(candidate, "INLET_GRID")
                    if early is not None:
                        return early
                    samples.append((branch, float(log_G), pressure))
            for branch in sorted({item[0] for item in samples}):
                branch_samples = [item[1:] for item in samples if item[0] == branch]
                for (ga, fa), (gb, fb) in zip(branch_samples[:-1], branch_samples[1:]):
                    if gb - ga > 0.20:
                        continue
                    if abs(fa) < 2e-7:
                        candidate = inlet_states(ga)[branch][1]
                        early = check_inlet(candidate, "INLET_NEAR_ZERO")
                        if early is not None:
                            return early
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
                            candidate = inlet_states(log_root)[branch][1]
                            early = check_inlet(candidate, "INLET_BRACKET_REFINEMENT")
                            if early is not None:
                                return early
                        except Exception:
                            continue

                def pressure_at_log_g(log_G: float) -> float:
                    states = inlet_states(log_G)
                    if branch >= len(states):
                        raise ValueError("critical-pressure branch disappeared")
                    return states[branch][0]

                for log_root in tangent_candidates(
                    branch_samples, pressure_at_log_g, threshold=0.02, acceptance=2e-7
                ):
                    candidate = inlet_states(log_root)[branch][1]
                    early = check_inlet(candidate, "INLET_TANGENT_REFINEMENT")
                    if early is not None:
                        return early

        candidate, self.inlet_supplement_info = search_feasible_inlet(
            self, case, variant=variant
        )
        evaluation_count += self.inlet_supplement_info["residual_evaluations"]
        if candidate is not None:
            return check_inlet(candidate, "FEASIBLE_INLET_SUPPLEMENT")

        return self._outlet_result(
            case, variant, evaluation_count, "BRACKET_AND_NEAR_ZERO_SCAN_NOT_COMPLETENESS_PROOF"
        )
