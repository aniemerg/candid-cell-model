"""SIRT5 desuccinylation of HMGCS2, OPR-Q9NXA8-P54868.

The step comes from the cited record, Rardin et al. 2013, Cell Metab
18:920-933, PMID 24315375: SIRT5 is the mitochondrial desuccinylase, its loss
raises succinylation across matrix metabolic enzymes, and HMGCS2 (P54868) is
among the hypersuccinylated targets whose activity falls, with ketogenesis
reduced. Measured: the pair, the matrix compartment, the mark, and the
direction on HMGCS2 activity. Assumed: the rate constants carried over from
the CPS1 route of l03_sirt5_cps1 and one mark per enzyme unit. As for IDH2 in
l03b_sirt5_idh2, the reported effect is on activity, so the marked form is an
intact but inactive enzyme and carries no extra degradation; the loss its
owner applies in l03_hmgcs2 stays on the active pool alone, which means a
marked enzyme is spared that loss until it is restored. That is a known
simplification of this family of files, not a claim about stability.

What changes over time: active matrix HMGCS2 acquires succinyl marks from
matrix succinyl-CoA and SIRT5 returns it to the active pool at the cost of
one NAD+. What another component sees: runs.contributions.l03_hmgcs2 reads
active_hmgcs2 for the condensation of acetyl-CoA with acetoacetyl-CoA to
HMG-CoA, so the HMG-CoA pool of runs.contributions.l06_auh and the ketone
route it feeds move with the mark, and matrix acetyl-CoA of
runs.contributions.l03_pdk4 is spared when the enzyme is held inactive.
Succinyl-CoA, CoA, matrix NAD+ and nicotinamide are debited and returned
through their own pools and SIRT5 is retained.

Reuse: SuccinylMark, Desuccinylation and the single matrix SIRT5 stock with
its one supply and one loss come from runs.contributions.l03_sirt5_cps1.
HMGCS2 supply and loss stay with l03_hmgcs2.

Implemented and not executed in this run.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_hmgcs2 import active as hmgcs2
from runs.contributions.l03_oxidation import nad
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_sirt5_cps1 import Desuccinylation, SuccinylMark, sirt5
from runs.contributions.l05_sirt4 import nam
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_propionyl import succinyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell

marked = cell.stock(matrix, "succinylated_hmgcs2", U)
ribose = cell.stock(matrix, "acyl_adp_ribose_from_hmgcs2", U)

parts: tuple[Component, ...] = (
    SuccinylMark(enzyme=hmgcs2, donor=succinyl, marked=marked,
                 free=coa).named("l03b_hmgcs2_succinylation"),
    Desuccinylation(enzyme=sirt5, marked=marked, restored=hmgcs2, donor=nad,
                    nicotinamide=nam, product=ribose).named("l03b_sirt5_hmgcs2_desuccinylation"),
    Access(pool=marked).named("l03b_succinylated_hmgcs2_access"),
)
# Illustrative comparison: in the ketogenic cohort that supplies HMGCS2,
# raise matrix succinyl-CoA and follow HMG-CoA and acetoacetate, then repeat
# with SIRT5 absent. Marked enzyme counts toward the HMGCS2 balance.
# Not run here.
start: dict[Stock, Quantity] = {marked: 0 * U, ribose: 0 * U}
