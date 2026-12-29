"""R-HSA-9928887, formation of the CCNA2:CDK1 complex. l10_cak_cdk1_ccna
commits a weakly paired cyclin A2-CDK1 pool to Thr161 but states that
the pairing itself is not resolved there: the pool arrives by an
optional supply. This resolves it, so the same pool is now made from
the cell's own subunits and its commitment responds to them.

What limits the step: available cyclin A2 (l01_fmnl2) and free CDK1
(`mitotic_available_cdk1`, l06_ireb2). Cyclin A2 is also taken by the
lumped cytosolic pairing of l01_fmnl2, by ER retention on SCAPER
(l06_scaper), by the CDK2 route (l05_a2cdk2) and by its own degradation
(l09_ccna2); CDK1 by cyclin B1 (l06_ireb2) and by cyclin A1
(l06_ccna1_cdk1). How that affects the next use of the product: the
committed pair becomes the exportable active kinase of l11_ccna_export
through the CAK step, so each unit paired here follows the resolved
route with its ATP and CAK cost instead of the lumped one, and each
holds one CDK1 away from the cyclin B1 and A1 pairs.

The reverse step is not duplicated: the uncommitted pair already falls
apart in l10_cak_cdk1_ccna, returning cyclin A2 and CDK1. The lumped
cytosolic route of l01_fmnl2 stays as it is, so a unit of cyclin A2
follows one route or the other and no unit is counted twice.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_fmnl2 import cdk, cyclin
from runs.contributions.l06_ccna1_cdk1 import CyclinAOnePairing
from runs.contributions.l10_cak_cdk1_ccna import pre


class CyclinATwoPairing(CyclinAOnePairing):
    source = (
        "Reactome R-HSA-9928887 counts one P20248 with one P06493. "
        "PMID 19061641 (Merrick 2008, human cells), already cited in "
        "l10_cak_cdk1_ccna: cyclin A joins CDK1 only after the CDK2 "
        "complexes plateau, with CDK7 acting catalytically. The "
        "event's other references are not re-read here and no "
        "association rate is taken from any of them. Borrowed, as for "
        "cyclin A1: the 1/(U T) cyclin-CDK1 pairing of l06_ireb2 and "
        "l01_fmnl2. Assumed: pairing into the uncommitted nuclear pool "
        "with rapid exchange of the mitotic CDK1 stock between "
        "compartments, which that module already assumes for the "
        "subunits it returns."
    )


# No new stock. Available cyclin A2, free CDK1 and the uncommitted pair
# keep their owners (l01_fmnl2, l06_ireb2, l10_cak_cdk1_ccna) and their
# one policy each; the cyclin A2 policy is added with this change in
# l01_fmnl2, since several contributions spend that pool.
parts: tuple[Component, ...] = (
    CyclinATwoPairing(cyclin=cyclin, kinase=cdk, pre=pre).named("l06_ccna2_cdk1_pairing"),
)
start: dict[Stock, Quantity] = {}
