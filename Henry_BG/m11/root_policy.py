"""Merge numerical roots by pressure, flux and equation residual."""
import math

NEAR_INTERNAL_G_RTOL = 1e-5
NEAR_INTERNAL_PC_ATOL_PA = 5.0
NEAR_INTERNAL_PC_RTOL = 1e-5


def value(root, name):
    return root[name] if isinstance(root, dict) else getattr(root, name)


def residual_norm(case, root):
    return max(abs(math.log(value(root, "G")**2 * value(root, "Acrit"))),
               abs(value(root, "pressure_residual") / case.P0))


def branch(case, root):
    distance = value(root, "l_n_raw")
    return "inlet" if distance <= 0 else "internal" if distance < case.L_channel else "outlet"


def roots_are_close(case, left, right):
    region = branch(case, left)
    if region != branch(case, right):
        return False
    dg = abs(value(left, "G") - value(right, "G")) / min(value(left, "G"), value(right, "G"))
    dp = abs(value(left, "Pc") - value(right, "Pc"))
    standard = dg < 2e-6 and dp/min(value(left, "Pc"), value(right, "Pc")) < 2e-6
    if region == "internal":
        pc_tolerance=max(NEAR_INTERNAL_PC_ATOL_PA,
                         NEAR_INTERNAL_PC_RTOL*min(value(left,"Pc"),value(right,"Pc")))
        return standard or (dg <= NEAR_INTERNAL_G_RTOL and dp <= pc_tolerance)
    return standard


def merge_root_candidates(case, candidates):
    """Complete-link groups prevent a chain of near roots spanning a wide range.

    Pick the smallest equation residual without consulting any experimental G.
    """
    groups = []
    for root in sorted(candidates, key=lambda r: (-value(r, "G"), value(r, "Pc"))):
        group = next((g for g in groups if all(roots_are_close(case, root, old) for old in g)), None)
        if group is None:
            groups.append([root])
        else:
            group.append(root)
    retained, audit = [], []
    for group in groups:
        chosen = min(group, key=lambda r: (residual_norm(case, r), -value(r, "G"), value(r, "Pc")))
        retained.append(chosen)
        if len(group) > 1:
            audit.append({"branch": branch(case, chosen), "raw_count": len(group),
                          "representative_G": value(chosen, "G"),
                          "representative_Pc": value(chosen, "Pc"),
                          "selection": "MIN_EQUATION_RESIDUAL_NO_EXPERIMENT",
                          "candidates": [{"G": value(r, "G"), "Pc": value(r, "Pc"),
                                          "L_dev": value(r, "L_dev"),
                                          "residual_norm": residual_norm(case, r)} for r in group]})
    return sorted(retained, key=lambda r: value(r, "G"), reverse=True), audit
