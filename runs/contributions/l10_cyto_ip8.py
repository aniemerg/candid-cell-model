"""R-HSA-1855194. Compare XPR1 export at equal IP6 across
IP6K1 versus IP6K3 availability. PPIP5K2 supplies local 1-IP7.
Sum IP6, both IP7 isomers and downstream IP8 rings including the
existing nuclear cohort. Each completed two-step path spends two
ATP. Erasure of 1-IP7 instead releases one free phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_ppip5k2 import enzyme, ip8, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ip6k3 import ThirdInsP6Kinase, active
from runs.contributions.l10_nuclear_ip8 import OneFirst
from runs.contributions.l10_nudt4 import ip6, ip6k1, ip7 as five_ip7
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CytosolicOneFirst(OneFirst):
    source = (
        "Reactome R-HSA-1855194 PMID 17412958. Use same PPIP5K2 "
        "activity as in l10_nuclear_ip8 with local 1-IP7. Borrow "
        "0.5/(U² T) IP6K1 coefficient from IP6 under dilute conditions."
    )


class ThirdKinaseCompletion(ThirdInsP6Kinase):
    source = (
        "Alternative Q96PC2. Borrow 9 U and 1 U IP6 and ATP "
        "midpoints from l10_ip6k3 for 1-IP7 and ATP respectively. "
        "Assume same 1/T turnover and low combined occupancy."
    )


ip7 = cell.stock(cytosol, "one_ip7", U)
parts: tuple[Component, ...] = (
    CytosolicOneFirst(one=enzyme, five=ip6k1, precursor=ip6, intermediate=ip7, alternate=five_ip7, product=ip8,
                       atp=atp_c, adp=adp_c, pi=phosphate_c, second=0.5 / (U * U * T)),
    ThirdKinaseCompletion(enzyme=active, six=ip7, seven=ip8, atp=atp_c, adp=adp_c),
    Access(pool=ip7).named("cytosolic_one_ip7_access"),
)
start: dict[Stock, Quantity] = {ip7: 0 * U}
