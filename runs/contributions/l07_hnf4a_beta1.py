"""A beta1-containing AMPK alternative can reach the same HNF4α pool.

OPM-Q9Y478-P41235. PMID 12740371 supports the substrate at AMPK
family level. Select the existing alpha1-beta1-gamma2 trimer
(CPX-5786), retaining PRKAB1 as scaffold and alpha1 as catalyst.
Assume rapid nuclear access as in l10_pgc1a. Hepatocyte beta1
abundance (PMID 35579278) does not specify intact active trimer
or nuclear exposure. Do not add beta1 supply or an independent
phosphorylation site. No measured substrate preference inferred.

At equal HNF4α and absent alpha2 activity compare high versus low
AMP with ATP held initially equal. The beta1 route diverts chains
from dimerization and F7 activation and shares ATP with glycogen
regulation. Each transfer spends one ATP and forms one ADP. Both
trimers populate the same excluded stock and remain catalytic.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l05_ampk_eef2k import AMPKInput
from runs.contributions.l07_hnf4a import chain, excluded
from runs.contributions.l10_ampk import active, atp_c, adp_c, amp


class BetaOneHnf4(AMPKInput):
    source = "Borrow gamma2 AMP response and 0.4/(U² T) transfer from eEF2K, PMID 26542978."


parts: tuple[Component, ...] = (
    BetaOneHnf4(trimer=active, kinase=chain, marked=excluded, atp=atp_c, adp=adp_c, signal=amp, boost=9),
)
start: dict[Stock, Quantity] = {}
