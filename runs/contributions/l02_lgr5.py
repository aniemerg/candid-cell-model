"""Q2MKA7. Which surface ligase is occupied by secreted RSPO1?

Human ectodomain structure PDB 4KNG shows RSPO1 bridging LGR5 and
RNF43. Resolve ligand capture before ligase recruitment. Follow
reversible occupancy only, without inferring internalization kinetics
or direct LGR5:RNF43 binding. Assume bound RNF43 cannot access
WNT3A-FZD-LRP6 during residence. Keep LGR4:ZNRF3 withdrawal in
l06_rspo1 and RNF43 allocation with the RSPO3 cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l09_rnf43 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dpy19l3 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RspoBridge(ProteoglycanRetention):
    source = (
        "Use LGR6 unit encounter 1/(U T) and 2 T residence on both "
        "steps. Require prior LGR5 occupancy in this branch, an "
        "ordered approximation to cooperative recognition."
    )


receptor, pair, bridge = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_lgr5", "surface_lgr5_rspo1", "surface_lgr5_rspo1_rnf43",
))
parts: tuple[Component, ...] = (
    Access(pool=outside).named("secreted_rspo1_access"),
    Access(pool=pair).named("lgr5_rspo1_access"),
    # l09_rnf43_auto tags RNF43 in the bridge beside its release. One policy, published here.
    Access(pool=bridge).named("lgr5_rspo1_rnf43_access"),
    RspoBridge(core=receptor, partner=outside, bound=pair, off=0.5 / T).named("lgr5_bind"),
    RspoBridge(core=pair, partner=active, bound=bridge, off=0.5 / T).named("lgr5_recruit"),
)
# Vary LGR5 at matched RSPO1 secretion. Compare LGR4 withdrawal
# and RNF43 activity. Add pair and bridge to RSPO1 and LGR5 totals,
# bridge alone to RNF43.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
