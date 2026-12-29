"""Henry-BG solver. Single-phase liquid input, SI units. No experiments required."""

import argparse
import csv
import math
from pathlib import Path

import numpy as np
from iapws import IAPWS97

if __package__:
    from .solver import ForwardCase, HenryBGSolver
    from .solver.hydraulics import B_HENRY, henry_N, onset_density
else:
    from solver import ForwardCase, HenryBGSolver
    from solver.hydraulics import B_HENRY, henry_N, onset_density

LIMIT = 2.0e-6


def case_from_row(row):
    pb = str(row.get("Pb_Pa", "")).strip()
    if pb.lower() in ("", "nan", "none"):
        pb = "101325"
    length = float(row["L_m"])
    return ForwardCase(
        float(row["P0_Pa"]),
        float(row["T0_K"]),
        float(pb),
        float(row["D_m"]),
        length,
        length,
        float(row["epsilon_m"]),
        float(row["K_entry"]),
    )


def solver(case, saturated):
    s = HenryBGSolver()
    if saturated:
        # Explicit saturated-liquid inlet, scoped to this solver instance.
        sat = IAPWS97(P=case.P0 * 1e-6, x=0)
        if abs(sat.T - case.T0) >= 1e-6:
            raise ValueError("T0_K must equal the IF97 saturation temperature")
        liq = s.properties._convert(sat)
        vap = s.properties.sat_vapor(case.P0)
        s.properties.state_PT = lambda p, t: liq
        s._upstream = lambda c: (liq, vap, float(sat.mu), vap.cp / vap.cv)
    return s


class RangeError(ValueError):
    pass


NORMAL = ("OK_INTERNAL_FLASH", "OK_INLET_FLASH_BOUNDARY")


def solve(r, saturated=False):
    d = dict(
        solver_status="EXCEPTION", category="other_error", accepted=False, warning="", error=""
    )
    try:
        c = case_from_row(r)
        if not 700 < c.Pb < c.P0 < 16.5e6:
            raise RangeError("pressure bounds")
        s = solver(c, saturated)

        z = s.solve(
            c, G_initial=50000.0, Pc_initial=0.7 * c.P0, variant="segmented", grid_scale=2
        )
        v = z.trial
        d.update(
            solver_status=z.status,
            warning=z.warning,
            residual_norm=z.residual_norm,
            stage=z.stage,
            grid_evaluations=z.nfev,
        )
        if v is None:
            d.update(category="no_solution" if z.status.startswith("FAILED") else "other_error")
        else:
            d.update(
                trial_G_kg_m2_s=v.G,
                trial_Pc_Pa=v.Pc,
                Pn_Pa=v.Pn,
                P_start_Pa=v.P_start_effective,
                l_n_raw_m=v.l_n_raw,
                l_n_used_m=v.l_n_used,
                L_dev_m=v.L_dev,
                x_c=v.x_c,
                pressure_residual_Pa=v.pressure_residual,
                pressure_residual_relative=v.pressure_residual / c.P0,
                dp_entry_Pa=v.dp_entry,
                dp_f_l_Pa=v.dp_f_l,
                dp_f_tp_Pa=v.dp_f_tp,
                dp_acc_Pa=v.dp_acc,
            )
            if "FALLBACK" in z.status:
                d.update(
                    category="outlet_fallback" if "OUTLET" in z.status else "single_phase_fallback"
                )
            elif z.status in NORMAL:
                st = v.P_start_effective
                pm = 0.5 * (st + v.Pc)
                theta = float(s.relaxation_time_ms(c, st, v.Pc))
                dev = onset_density(st) * v.L_dev * 1000 / v.G
                phi = -math.expm1(-dev / theta)
                fl = -math.expm1(-B_HENRY * v.L_dev / c.D)
                nh = henry_N(v.xE_c)
                rc = math.log(v.G**2 * v.Acrit)
                norm = max(abs(rc), abs(v.pressure_residual / c.P0))
                d.update(
                    critical_residual_log=rc,
                    Acrit=v.Acrit,
                    Pm_Pa=pm,
                    tdev_ms=dev,
                    Theta_BP_ms=theta,
                    Phi=phi,
                    F_L=fl,
                    N_H=nh,
                    xE_c=v.xE_c,
                    N_eff=v.N_c,
                    above_old_cache=pm > 9e6,
                )
                if not (math.isfinite(norm) and norm <= LIMIT and z.residual_norm <= LIMIT):
                    d.update(category="residual_failed")
                elif not (
                    c.Pb < v.Pc < st <= c.P0
                    and v.G > 0
                    and theta > 0
                    and 0 < phi <= 1
                    and 0 <= v.x_c < 1
                    and 0 < v.L_dev <= c.L_channel
                    and (v.l_n_raw > 0) == (z.status == NORMAL[0])
                    and math.isclose(v.x_c, fl * nh * phi * v.xE_c, rel_tol=1e-10, abs_tol=1e-14)
                    and math.isclose(v.N_c, nh * phi, rel_tol=1e-10, abs_tol=1e-14)
                ):
                    d.update(category="diagnostic_failed")
                else:
                    d.update(accepted=True, category="normal")
    except Exception as exc:
        d.update(
            category="property_out_of_range"
            if isinstance(exc, (RangeError, NotImplementedError))
            or "outside supported range" in str(exc)
            else "other_error",
            error=str(exc),
        )
    if d["accepted"]:
        d.update(Gc_kg_m2_s=v.G, Pc_Pa=v.Pc)
    return {k: (a.item() if isinstance(a, np.generic) else a) for k, a in d.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    fields = [
        "proposal_index",
        "accepted",
        "solver_status",
        "category",
        "Gc_kg_m2_s",
        "Pc_Pa",
        "Theta_BP_ms",
        "Phi",
        "residual_norm",
        "warning",
        "error",
    ]
    with args.input.open(encoding="utf-8-sig", newline="") as src:
        reader = csv.DictReader(src)
        required = {"P0_Pa", "T0_K", "D_m", "L_m", "epsilon_m", "K_entry"}
        if not required.issubset(reader.fieldnames or []):
            parser.error("Required columns: " + ", ".join(sorted(required)))
        with args.output.open("x", encoding="utf-8", newline="") as dest:
            writer = csv.DictWriter(dest, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            for i, row in enumerate(reader, 1):
                answer = solve(row, saturated=row.get("saturated") == "1")
                writer.writerow(dict(proposal_index=row.get("proposal_index", i), **answer))


if __name__ == "__main__":
    main()
