"""R-HSA-9929532. Cytoplasmic cyclin A2-CDK1 primes Bora for Aurora A.

With G2 Bora, latent PLK1 and Aurora A supplied as in l05_bora, compare
active PLK1 when only cyclin A2-CDK1 is present against the cyclin B1
route already there. Cyclin A2-CDK1 reaches the cytosol through
l11_ccna_export, now fed by CAK in l10_cak_cdk1_ccna, so PLK1 activation
can start before cyclin B1-CDK1 is active. Each priming moves one Bora
to the primed pool that binds Aurora A and uses one ATP. The kinase is
retained. No new stock. Bora supply, loss and its policy stay in
l05_bora. Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_fmnl2 import enzyme as ccna_cdk1
from runs.contributions.l05_bora import naive, primed
from runs.contributions.l10_exchange import adp_c, atp_c


class CyclinABoraPriming(Component):
    source = (
        "Reactome R-HSA-9929532, Q6PGQ7 with P20248 and P06493. Silva "
        "Cascales et al. 2021 Life Sci Alliance 4:e202000980 (PMID "
        "33402344), human cells: cyclin A2 appears in the cytoplasm at "
        "the S/G2 border, only cytoplasmic cyclin A2 interacts with "
        "Bora and PLK1, and cyclin A2-CDK2 can activate PLK1 through "
        "Bora phosphorylation. Thomas et al. 2016 (PMID 27068477): CDK "
        "phosphorylation of Bora is needed for Aurora A to activate "
        "PLK1. The 2021 assay used CDK2. Reactome assigns CDK1, and "
        "the only cytosolic cyclin A2 kinase in the cell is the CDK1 "
        "pair, so that pair is used. "
        "Borrowed: the l05_bora 1/(U² T) priming at unit kinase and "
        "ATP, so the two cyclins are equivalent per unit amount. "
        "Assumed: one priming event stands for the several CDK sites, "
        "no dephosphorylation, and no p21 restriction of the cytosolic "
        "pool."
    )
    cdk: Stock = reads_amount(U)
    naive: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(
        rate=priming * cdk * naive * atp,
        per_cycle=[move(1, naive, primed), move(1, atp, adp)], publish_extent=True,
    )


parts: tuple[Component, ...] = (
    CyclinABoraPriming(cdk=ccna_cdk1, naive=naive, primed=primed, atp=atp_c,
                       adp=adp_c).named("l10_ccna2_cdk1_bora_priming"),
)
start: dict[Stock, Quantity] = {}
