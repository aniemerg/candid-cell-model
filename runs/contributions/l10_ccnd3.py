"""P30281. At fixed preactivated D3-CDK4 compare CELF1-eIF2
capture and FOXM1c release across nuclear import rates. Sum
cytosolic and nuclear pairs accounting for retirement in each.
Use a permissive p27 background with no stoichiometric inhibition.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_celf1 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cdk4 import Foxm1cRelease, factor, bound, marked, atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class DThreeLocalization(Component):
    source = (
        "PMID 16782892 p27 localization affects D3-CDK4 compartment "
        "without requiring a change to Thr172. Assume the supplied "
        "active pairs retain this mark. Lump localization partners "
        "into 1 T mean entry and 2 T mean nuclear dwell before loss."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    entry = parameter(1 / T, nonnegative=True)
    exit_rate = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=entry * outside, publish_total=True)
    leave = flow(source=inside, target=outside, rate=exit_rate * inside, publish_total=True)


class DThreeRelease(Foxm1cRelease):
    source = (
        "PMID 8343202 D3-CDK4 RB phosphorylation in vitro. Assume "
        "the FOXM1c-bound subset is responsive at the D1 coefficient "
        "1/(U² T), no additional activation or E2F response."
    )


nuclear = cell.stock(nucleus, "active_cyclin_d3_cdk4", U)
parts: tuple[Component, ...] = (
    DThreeLocalization(outside=active, inside=nuclear),
    DThreeRelease(kinase=nuclear, bound=bound, marked=marked, free=factor, atp=atp_c, adp=adp_c),
    Access(pool=active).named("cytosolic_d3_access"),
    Access(pool=nuclear).named("nuclear_d3_access"),
    degradation(nuclear, 0.1 / T, source="Borrow cytosolic D3-CDK4 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {nuclear: 0 * U}
