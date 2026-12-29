"""Search for an admissible inlet solution in feasible coordinates."""

import math

import numpy as np
from scipy.optimize import least_squares

from .hydraulics import nucleation_onset_pressure, residual_norm, sat_state

ROOT_SEARCH_VERSION = "feasible_inlet_before_outlet_v1"


def search_feasible_inlet(solver, case, *, variant):
    """Never use experimental G or change the equations/acceptance threshold.

    Pc is bounded as in the original search. G is parametrized between the
    inlet-onset boundary and the entry-head bound, so initial states avoid
    both ln>L and Pc>Pstart. This is finite multistart search, not completeness.
    """
    liquid, _, mu, _ = solver._upstream(case)

    pn = nucleation_onset_pressure(case.T0)
    low = max(case.Pb * 1.000001, 701.0)
    high = min(case.P0 * 0.999999, pn * 0.999999)
    info = {
        "version": ROOT_SEARCH_VERSION,
        "valid_starts": 0,
        "invalid_starts": 0,
        "residual_evaluations": 0,
        "invalid_evaluations": 0,
        "status": "NOT_APPLICABLE",
        "finite_search_not_completeness_proof": True,
    }
    if not low < high or not case.P0 > pn or not 1 + case.K_entry > 0:
        return None, info

    def phase_valid(pc):
        try:
            sat = sat_state(float(pc))
            x = (liquid.s - sat.sf) / (sat.sg - sat.sf)
            return 0 < x < 1
        except (ValueError, OverflowError):
            return False

    if not phase_valid(high):
        if not phase_valid(low):
            info["status"] = "NO_BRACKET_FOR_ADMISSIBLE_QUALITY"
            return None, info
        a, b = low, high
        for _ in range(42):
            mid = (a + b) / 2
            if phase_valid(mid):
                a = mid
            else:
                b = mid
        high = a * (1 - 1e-8)
    gb = math.sqrt(2 * (case.P0 - pn) / (liquid.v * (1 + case.K_entry)))
    gmin = max(100.0, gb * (1 + 1e-10))
    if gmin >= 2e6:
        return None, info

    def decode(y):
        pc = math.exp(float(y[0]))
        gmax = min(2e6, math.sqrt(2 * (case.P0 - pc) / (liquid.v * (1 + case.K_entry))))
        if gmax <= gmin:
            raise ValueError("EMPTY_FEASIBLE_INLET_INTERVAL")
        g = gmin + float(y[1]) * (gmax - gmin)
        return g, pc

    def evaluate(y):
        g, pc = decode(y)
        trial = solver.trial(case, g, pc, variant=variant)
        if trial.l_n_raw > 0:
            raise ValueError("NOT_AN_INLET_CANDIDATE")
        return trial, np.asarray([math.log(g * g * trial.Acrit), trial.pressure_residual / case.P0])

    def residual(y):
        info["residual_evaluations"] += 1
        try:
            return evaluate(y)[1]
        except (ValueError, OverflowError, ZeroDivisionError):
            info["invalid_evaluations"] += 1
            return np.asarray([5.0, 5.0])

    bounds = ([math.log(low), 1e-10], [math.log(high), 1 - 1e-10])
    for fraction in [0.99, 0.97, 0.94, 0.88, 0.75, 0.5, 0.2]:
        pc = low + fraction * (high - low)
        for u in [0.15, 0.5, 0.85]:
            y0 = np.asarray([math.log(pc), u])
            try:
                evaluate(y0)
            except (ValueError, OverflowError, ZeroDivisionError):
                info["invalid_starts"] += 1
                continue
            info["valid_starts"] += 1
            fit = least_squares(
                residual,
                y0,
                bounds=bounds,
                diff_step=1e-6,
                ftol=1e-11,
                xtol=1e-11,
                gtol=1e-11,
                max_nfev=160,
            )
            try:
                trial, _ = evaluate(fit.x)
                norm = residual_norm(case, trial)
                if math.isfinite(norm) and norm <= 2e-6:
                    info["status"] = "VALID_INLET_FOUND"
                    return trial, info
            except (ValueError, OverflowError, ZeroDivisionError):
                pass
    info["status"] = "NO_CANDIDATE_FOUND"
    return None, info
