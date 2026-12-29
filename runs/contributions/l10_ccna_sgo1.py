"""R-HSA-9929721. Cyclin A2-CDK1 primes SGO1-PP2A for cohesin binding.

Supply the post-envelope SGO1-PP2A cohort of l01_sgo1 and compare
protected STAG2 domains when cyclin A2-CDK1 is present and cyclin B1-CDK1
is not. Cyclin A2-CDK1 is removed by APC in l09_ccna2 while the
checkpoint is still on, so this route primes SGO1 early in prometaphase
and then fades, leaving the cyclin B1 route. Each mark moves one unit to
the Thr346-phosphorylated pool that binds cohesin and uses one ATP. The
kinase is retained. No new stock. Implemented and parse-checked only.
Not run.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l01_fmnl2 import enzyme as ccna_cdk1
from runs.contributions.l01_sgo1 import free, primed
from runs.contributions.l10_ccna_bora import CyclinABoraPriming
from runs.contributions.l10_exchange import adp_c, atp_c


class CyclinAShugoshinPriming(CyclinABoraPriming):
    source = (
        "Reactome R-HSA-9929721, Q5FBB7 with P20248 and P06493. Liu et "
        "al. 2013 Nat Cell Biol 15:40 (PMID 23242214), human cells: "
        "CDK-mediated mitotic phosphorylation of SGO1 enables its "
        "direct binding to cohesin and its protection function. "
        "Dumitru et al. 2017 eLife 6:e29303 (PMID 29154753): "
        "phosphoproteomics of cyclin A/Cdk1 substrates in "
        "prometaphase. Pagliuca et al. 2011 (PMID 21816347): cyclin A2 "
        "interactors. None gives a rate or the share of Thr346 "
        "phosphate owed to each cyclin. "
        "Borrowed: the l01_sgo1 1/(U² T) transfer at unit kinase and "
        "ATP, so the two cyclins are equivalent per unit amount. "
        "Assumed: the same single priming site and no mark removal."
    )


parts: tuple[Component, ...] = (
    CyclinAShugoshinPriming(cdk=ccna_cdk1, naive=free, primed=primed, atp=atp_c,
                            adp=adp_c).named("l10_ccna2_cdk1_sgo1_priming"),
)
start: dict[Stock, Quantity] = {}
