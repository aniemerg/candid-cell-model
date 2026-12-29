"""Compare CYGB consumption and citrulline delivery during matched
calcium pulses at fixed mature NOS1. Count one effective phosphate
per CaMKI-marked dimer until retirement. AKT and CaMKI select from
the same unmodified cohort. Mixed marking remains unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_nos1 as nos
from runs.contributions.l06_camk1 import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PartialInhibition(Component):
    source = (
        "OmniPath Q14012-P29475 PMID 10400690 recombinant nNOS "
        "CaM kinase study including CaMKI alpha. At about 0.5 phosphate "
        "per subunit, Vmax fell about 30 percent with little change in "
        "arginine or calmodulin half response. Use one effective mark "
        "per dimer as a cohort approximation, no human site assignment. "
        "Apply the Vmax ratio to the existing dilute turnover scale, "
        "keep its calcium proxy and buffered cofactors. Assume unit "
        "kinase encounter and no reset over the pulse."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    arg: Stock = reads_amount(U)
    cit: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    o2: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(0.35 / (U * U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * free * atp,
                 per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)
    produce = cycle(
        rate=activity * marked * arg * reduced * o2 * ca / (1 * U + ca),
        per_cycle=[move(2, arg, cit), move(3, reduced, oxidized), spend(4, o2), form(2, product)],
        publish_extent=True,
    )


marked = cell.stock(cytosol, "camki_marked_nos1_dimer", U)
parts: tuple[Component, ...] = (
    PartialInhibition(kinase=active, free=nos.enzyme, marked=marked, atp=atp_c, adp=adp_c,
                      ca=nos.calcium, arg=nos.arginine, cit=nos.citrulline, reduced=nos.nadph,
                      oxidized=nos.nadp, o2=nos.oxygen, product=nos.nitric_oxide),
    degradation(marked, 0.1 / T, source="Retire dimer and phosphate at basal 10 T lifetime."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
