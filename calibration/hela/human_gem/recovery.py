"""Independent acute purine response. Saha et al., Mol Cell 2014.

https://doi.org/10.1016/j.molcel.2014.05.028 Figures 1A, S1A, 3A.
The observation is radiolabel incorporation over an hour per 10^5 cells.
Compare gross de novo IMP completion per viable cell-hour, normalized to
the corresponding fed control. Neither formate enrichment nor Akt state
is supplied. No optimization against these observations.
"""

import numpy as np

from runs.hela.cell import POS, Condition
from runs.hela_gem.adapter import Adapter, shared_cell
from runs.hela_gem.culture import Culture, advance
from runs.hela_gem.files import write_csv, write_json
from runs.hela_gem.material import medium
from runs.hela_gem.network import EXT, J

# Approximate visual readings to within a few percentage points.
# Fig. 1A control ~3100 cpm/h/10^5 cells. S1A has its own control.
# R, L and K are the only paired returns in HeLa. Other returns in
# Fig. S1B concern HCT116 cells. Do not combine the two cell types.
DEPRIVED = dict(R=45, L=47, K=35, I=43, Y=39, V=44)
RESTORED = dict(R=90, L=87, K=86)
REPORTERS = dict(
    IMP="MAR04038", PRPP="MAR04052", TKT_F6P="MAR04404", TKT_R5P="MAR04501", G6PD="MAR08971"
)


def totals(a, start, end):
    """Signed extents of actual reactions from both users of the matrix."""
    g = a.solver.genome
    if g is None:
        raise ValueError("The purine comparison uses all Human-GEM reactions")
    choice = np.zeros(g.ncol)
    for j, uses in end.history.items():
        choice[j] += uses.sum()
    for j, uses in start.history.items():
        choice[j] -= uses.sum()
    net = g.sites.incidence @ choice
    dx = end.state - start.state
    panel = a.net.paths @ dx[a.y.paths]
    net[g.projected] += panel
    cell_hours = a.cell.well.initial_cells * dx[POS["cell_hours"]]
    factor = 1000.0 / cell_hours
    out = {k + "_fmol_h": net[g.s.rx[r]] * factor for k, r in REPORTERS.items()}
    out.update(
        viable_cell_hours=cell_hours,
        translation_fmol_h=dx[a.y.made].sum() * factor,
        ribose_nonox_fmol_h=3 * dx[a.y.paths][J["nonox_R5"]] * factor,
        ribose_ox_fmol_h=dx[a.y.paths][J["ox_R5"]] * factor,
    )
    return out


def recovery(out, *, policy, interval, rtol, report):
    a = Adapter(shared_cell(), policy)
    # ATCC HeLa, DMEM, 10% FBS dialyzed against 0.9% saline. The
    # formulation number, well geometry and initial confluence are
    # unspecified. Assume high glucose, Q=4, same size as matched study.
    condition = Condition(glucose_mM=25.0, glutamine_mM=4.0)
    bath = medium(albumin=0.0271)
    options = dict(interval=interval, rtol=rtol)
    rows = []
    for key in ("fed", *DEPRIVED):
        report(f"Saha HeLa {key}, acute withdrawal and return")
        current = bath.copy()
        if key != "fed":
            current[EXT[key]] = 0.0
        start = Culture.start(a, condition=condition, bath=current)
        before = advance(a, start, 2.0, **options).end
        sampled = advance(a, before, 3.0, **options).end
        continued = advance(a, sampled, 4.0, **options).end
        replaced = sampled.renew(a, bath)
        returned = advance(a, replaced, 4.0, **options).end
        for arm, prior, last in (
            ("last_hour", before, sampled),
            ("continued", sampled, continued),
            ("return", replaced, returned),
        ):
            rows.append(
                dict(
                    nutrient=key,
                    arm=arm,
                    from_h=prior.time_h,
                    until_h=last.time_h,
                    **totals(a, prior, last),
                )
            )
    controls = {r["arm"]: r for r in rows if r["nutrient"] == "fed"}
    for row in rows:
        nutrient = row["nutrient"]
        arm = row["arm"]
        ctrl = controls[arm]
        for k in (*REPORTERS, "translation", "ribose_nonox", "ribose_ox"):
            field = k + "_fmol_h"
            row[k + "_pct"] = 100 * row[field] / ctrl[field] if abs(ctrl[field]) > 1e-12 else None
        observed = {"last_hour": DEPRIVED, "return": RESTORED, "continued": {}}[arm]
        row["formate_observed_pct_approx"] = observed.get(nutrient)
        row["PRPP_production_observed_pct"] = 58 if nutrient == "K" and arm == "last_hour" else None
        row["coarse_IMP_pct"] = None  # no corresponding equation
    write_csv(out / "saha_purines.csv", rows)
    write_json(
        out / "saha_conditions.json",
        dict(
            source="https://doi.org/10.1016/j.molcel.2014.05.028",
            measured="HeLa formate incorporation into all purines per 10^5 cells in Fig 1A and S1A, approximate fractions of local controls. PRPP production from reported 42% fall after lysine withdrawal.",
            proxy="Signed de novo IMP completion per viable cell-hour. No tracer model, PRPP pool model or input of the measured phosphorylation state.",
            medium="DMEM with 10% dialyzed serum. Assume high glucose and 4 mM glutamine. Initial cell density and serum lot are unknown.",
            timing="3 h deprivation. Assume a final-hour pulse. Also report continued deprivation during 3 to 4 h. A matched full medium renewal is used for the 1 h return.",
            denominator="Same-hour matched fed control, including the same medium renewal for return.",
            rates="Signed fmol per cell per hour in source direction. TKT can run in reverse. Ribose columns report the kinetic panel only.",
            reporters=REPORTERS,
            use="Exploratory comparison after implementation. No parameter fitting. Blank observations are unavailable.",
        ),
    )
