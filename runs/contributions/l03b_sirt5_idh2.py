"""SIRT5 desuccinylation restores IDH2 activity, OPR-Q9NXA8-P48735.

The step comes from the cited record, Zhou et al. 2016, EMBO Rep 17:811-822,
PMID 27113762: SIRT5 desuccinylates IDH2, succinylation at K413 lowers IDH2
activity, and SIRT5 loss raises IDH2 succinylation and reduces NADPH
production and the reduced-glutathione pool it supports. Measured: the pair,
the matrix compartment for both, the mark, and the direction on IDH2 activity
and NADPH. Assumed: the rate constants carried over from the CPS1 route and
one mark per dimer. Unlike the GLS route of l03b_sirt5_gls, the record here
reports an activity change rather than a loss of protein, so the marked form
is held as an inactive but intact dimer with no extra degradation, and it
keeps the loss its owner already applies through the active pool only.

What changes over time: active matrix IDH2 dimers acquire succinyl marks from
matrix succinyl-CoA and are returned to the active pool by SIRT5 at the cost
of one NAD+. What another component sees: runs.contributions.l03_idh2 reads
active_idh2_dimer for the matrix NADP+-dependent isocitrate reaction, so
matrix NADPH supply, which runs.contributions.l03_p5cs owns and shares, moves
with the mark; isocitrate and alpha-ketoglutarate of runs.contributions
.l10_idh3 are spared or spent with it. Succinyl-CoA (l10_propionyl), CoA
(l03_pdk4), matrix NAD+ (l03_oxidation) and nicotinamide (l05_sirt4) are all
debited and returned through their own pools, and SIRT5 is retained.

Reuse: SuccinylMark, Desuccinylation and the single matrix SIRT5 stock with
its one supply and one loss all come from runs.contributions.l03_sirt5_cps1.
This file adds a third client for that desuccinylase and no new copy of the
enzyme. IDH2 synthesis, import and dimer formation stay in l03_idh2.

Implemented and not executed in this run.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_idh2 import active as idh2_dimer
from runs.contributions.l03_oxidation import nad
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_sirt5_cps1 import Desuccinylation, SuccinylMark, sirt5
from runs.contributions.l05_sirt4 import nam
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_propionyl import succinyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell

marked = cell.stock(matrix, "succinylated_idh2_dimer", U)
ribose = cell.stock(matrix, "acyl_adp_ribose_from_idh2", U)

parts: tuple[Component, ...] = (
    SuccinylMark(enzyme=idh2_dimer, donor=succinyl, marked=marked,
                 free=coa).named("l03b_idh2_succinylation"),
    Desuccinylation(enzyme=sirt5, marked=marked, restored=idh2_dimer, donor=nad,
                    nicotinamide=nam, product=ribose).named("l03b_sirt5_idh2_desuccinylation"),
    Access(pool=marked).named("l03b_succinylated_idh2_access"),
)
# Illustrative comparison: raise matrix succinyl-CoA and follow matrix NADPH
# from l03_idh2, then repeat with SIRT5 absent. Marked dimers count toward the
# IDH2 balance and are not retired separately. Not run here.
start: dict[Stock, Quantity] = {marked: 0 * U, ribose: 0 * U}
