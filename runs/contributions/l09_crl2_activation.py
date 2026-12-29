"""R-HSA-8952626. Extend generic human CRL2 activation to optional
cytosolic FEM1C and LRR1 cohorts. Use matched receptor and CUL2:RBX1
sets without NEDD8 instead of preactivated inputs. Elongin B/C stays
on through transfer and returns by the existing active exchange.
Count one set and one Elongin pair per assembled intermediate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_elob import pair, ElonginExchange
from runs.contributions.l09_fem1c import active as fem
from runs.contributions.l09_lrr1 import active as lrr
from runs.contributions.l09_ube2f import CullinActivation
from runs.contributions.l09_ube2m import loaded, free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CytosolicCul2Transfer(CullinActivation):
    source = (
        "R-HSA-8952626 and PMID 17132228. One K699 transfer returning "
        "acetylated UBE2M. Borrow nuclear VHL transfer of 1/(U T) with "
        "permissive cofactor availability. No receptor-specific fit."
    )


fem_set, lrr_set, fem_bound, lrr_bound = (cell.stock(cytosol, key, U) for key in (
    "unneddylated_fem1c_sets", "unneddylated_lrr1_sets",
    "unneddylated_crl2_fem1c", "unneddylated_crl2_lrr1"))
parts: tuple[Component, ...] = tuple(
    part for label, precursor, assembled, active in (
        ("fem1c", fem_set, fem_bound, fem), ("lrr1", lrr_set, lrr_bound, lrr),
    ) for part in (
        ElonginExchange(pair=pair, partner=precursor, complexed=assembled).named("prepare_" + label),
        Access(pool=assembled).named("unneddylated_" + label + "_access"),
        CytosolicCul2Transfer(loaded=loaded, free=free, nascent=assembled, active=active).named("activate_crl2_" + label),
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (fem_set, lrr_set, fem_bound, lrr_bound)}
