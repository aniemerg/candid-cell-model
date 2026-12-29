"""Q2I0M5. Can LGR4 occupancy precede appreciable ligase capture?

PMIDs 29769720 and 21727895 motivate secreted RSPO4 acting via
LGR4. Use weak ZNRF3 association as a sensitivity case guided by
recombinant ectodomain comparisons (PMID 24050775). Follow early
surface occupancy only as in l02_lgr5. Assume bridged ligase cannot
commit LRP6 until release. Omit later uptake of this cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_lgr5 import RspoBridge
from runs.contributions.l06_rspo1 import lgr4, active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FourthSpondin(RspoBridge):
    source = (
        "Assume LGR5-like unit encounter, 2 T binary residence "
        "and fourfold faster ternary escape as a trial contrast. "
        "No conversion of binding assay concentrations into U."
    )


outside, pair, bridge = states = tuple(cell.stock(cytosol, name, U) for name in (
    "external_rspo4", "surface_rspo4_lgr4", "surface_rspo4_lgr4_znrf3",
))
parts: tuple[Component, ...] = (
    Access(pool=lgr4).named("lgr4_surface_access"),
    Access(pool=pair).named("rspo4_binary_access"),
    FourthSpondin(core=outside, partner=lgr4, bound=pair, off=0.5 / T).named("rspo4_bind"),
    FourthSpondin(core=pair, partner=active, bound=bridge, off=2 / T).named("rspo4_bridge"),
)
# Vary secreted RSPO4 at fixed RSPO1 and LGR4. Compare ZNRF3
# withdrawal and LRP6 lifetime. Both complexes count toward ligand
# and LGR4, only the bridge toward ZNRF3.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
