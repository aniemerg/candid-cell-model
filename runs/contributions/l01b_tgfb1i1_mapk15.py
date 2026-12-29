"""UPB-O43294-Q8TD08. ERK8 holds Hic-5 away from its partners.

PMID 16624805 (Saelzler et al. 2006, J Biol Chem; two-hybrid screen,
coimmunoprecipitation in mammalian cells, reporter assays and ERK8
knockdown in human airway epithelial cells): ERK8 (MAPK15) binds
Hic-5 (TGFB1I1) through Hic-5 LIM3 and LIM4, and suppresses Hic-5
enhanced coactivation of the androgen and glucocorticoid receptors.
The effect does not need ERK8 kinase activity, so binding itself is
the mechanism. No affinity or residence was measured.

This cell has no Hic-5 coactivator route. Its accessible Hic-5
(l12_tgfb1i1) neutralizes SMAD7, and PMID 18762808 maps that contact
to Hic-5 LIM3. One MAPK15 and one accessible Hic-5 form a reversible
pair. Hic-5 in the pair cannot take SMAD7, so more SMAD7 stays free
to block active TGFBR1 and SMAD2 phosphorylation falls. MAPK15 in the
pair is unavailable for ULK1 facilitation (l09_ulk), PTP1B editing
(l12_erk8) and ERR-alpha export (l01b_esrra_mapk15), and is outside
the free-pool loss owned by l09_ulk while held.

Assumed, not measured: exclusion of SMAD7 by bound ERK8, inferred
from the shared LIM3 requirement. The measured consequence is on
receptor coactivation and would need a Hic-5 coactivator step that
is not coded. The only MAPK15 pool with turnover is the activity
marked one of l09_ulk and it stands in for all MAPK15 here, although
kinase-dead ERK8 binds too. Count the pair once toward Hic-5 and
once toward MAPK15.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_ulk import mapk15
from runs.contributions.l12_tgfb1i1 import InhibitorBinding, hic5
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Erk8Hic5Pair(InhibitorBinding):
    source = (
        "PMID 16624805 kinase-independent binding. Rates assumed: the "
        "1/(U T) encounter at unit partners and 2 T residence that "
        "l12_tgfb1i1 uses for SMAD7 on the same Hic-5."
    )


pair = cell.stock(cytosol, "hic5_mapk15", U)
parts: tuple[Component, ...] = (
    Erk8Hic5Pair(inhibitor=mapk15, partner=hic5, bound=pair).named("l01b_tgfb1i1_mapk15_pair"),
)
# Compare SMAD7 held by Hic-5, blocked TGFBR1 and SMAD2 phosphorylation
# across a MAPK15 pulse at fixed Hic-5, SMAD7 and active receptor.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {pair: 0 * U}
