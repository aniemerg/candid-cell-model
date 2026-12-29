"""Newly translated p27 competes for assembled cyclin E1-CDK2.

P46527 GO:0004861. PMID 10393546, purified recombinant p27 and
activated cyclin E-CDK2 with RB and histone substrates, supports tight
binding and phosphorylation of complex-associated inhibitor. Model a
single inhibitory encounter. A separate available kinase can phosphorylate
the bound client in trans. Lump subsequent dissociation and eligibility
for the existing SKP2 reaction into that step. This assumes prompt release
and no residual inhibition by the free phosphorylated cohort.

Compare p27 capture at identical CDKN1B and E2F input. Follow
l04_cdk2.release.phosphorylate.extent. Include the inhibited stock
in both kinase and cyclin balances. For p27 include the pre-existing
SKP2 substrate as well as newly translated material and retired peptides.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l04_cdk2, l04_pum1, l09_skp2
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.nuclear_inventory import cell, nucleus


class CyclinInhibition(Component):
    source = (
        "P46527 and CPX-3295. Use 1/T effective import and a slower 0.1/T "
        "release than cyclin dissociation. Assume 1 U active complex and "
        "ATP give 1/T phosphorylation as for RB. Rates are synthetic. "
        "Use existing cyclin access allocation and nucleocytosolic ATP."
    )
    new: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    binding = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    enter = flow(source=new, target=free, rate=transit * new)
    inhibit = cycle(
        rate=binding * free * kinase,
        per_cycle=[spend(1, free), spend(1, kinase), form(1, held)],
        publish_extent=True,
    )
    dissociate = cycle(
        rate=release * held,
        per_cycle=[spend(1, held), form(1, free), form(1, kinase)],
    )
    phosphorylate = cycle(
        rate=activation * kinase * held * atp,
        per_cycle=[spend(1, held), spend(1, atp), form(1, client), form(1, kinase), form(1, adp)],
        publish_extent=True,
    )


free = cell.stock(nucleus, "free_p27", U)
held = cell.stock(nucleus, "p27_cyclin_e1_cdk2", U)
inhibition = CyclinInhibition(
    new=l04_pum1.p27, free=free, kinase=l04_cdk2.active, held=held,
    client=l09_skp2.client, atp=atp_c, adp=adp_c,
)
parts: tuple[Component, ...] = (inhibition,)
# The only source of this additional cohort is l04_pum1 translation.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
