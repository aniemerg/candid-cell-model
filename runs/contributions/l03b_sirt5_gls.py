"""SIRT5 desuccinylation keeps kidney-type glutaminase active, OPR-Q9NXA8-O94925.

The signed edge says only "positive". The cited record, Greene et al. 2019,
Proc Natl Acad Sci USA 116:12483, PMID 30910998, gives the step: GLS (O94925)
carries succinyl marks, SIRT5 (Q9NXA8) desuccinylates it, and loss of SIRT5
raises GLS succinylation and lowers GLS protein, so the positive effect is
stabilization of an already made enzyme rather than more synthesis. Measured:
the pair, the compartment, the mark, the desuccinylase, and the direction on
GLS abundance and glutamine catabolism. Assumed: both rate constants, one
mark per enzyme unit, and the size of the extra loss carried by the marked
form. The marked form is treated as inactive here, which is a simplification:
the record's primary readout is abundance, not specific activity.

What changes over time: active matrix GLS is succinylated from matrix
succinyl-CoA, the marked form is retired faster than the free enzyme, and
matrix SIRT5 returns marked chains to the active pool at the cost of one
NAD+. What another component sees: runs.contributions.l03_gls reads
gls_kga_sites as the enzyme of glutamine hydrolysis, so matrix glutamate and
ammonium supply fall when the mark accumulates, which is the downstream
partner the question asks for; matrix NAD+ (owned by l03_oxidation),
succinyl-CoA (l10_propionyl) and CoA (l03_pdk4) are all debited or returned
through the shared pools, and SIRT5 is retained.

Reuse rather than reimplementation: the SuccinylMark and Desuccinylation
components, the matrix SIRT5 stock with its one supply and loss, and the
acyl-ADP-ribose bookkeeping all come from runs.contributions.l03_sirt5_cps1,
which established them for CPS1. This file adds a second client for the same
desuccinylase and no second copy of the enzyme or its turnover. GLS synthesis
stays with the translation route in l03_gls, which keeps one owner.

Implemented and not executed in this run.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_gls import active as gls_sites
from runs.contributions.l03_oxidation import nad
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_sirt5_cps1 import Desuccinylation, SuccinylMark, sirt5
from runs.contributions.l05_sirt4 import nam
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_propionyl import succinyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation

marked = cell.stock(matrix, "succinylated_gls_kga", U)
ribose = cell.stock(matrix, "acyl_adp_ribose_from_gls_kga", U)

# The extra loss on the marked form is the stabilization the record reports:
# SIRT5 loss raised GLS succinylation and reduced GLS protein, with a
# ubiquitin-dependent route implicated. No rate for that route was located,
# so 0.2/T is assumed, four times the 0.05/T that l03_gls applies to the free
# enzyme sites (itself borrowed there from GLUD1). It is the one quantity
# that carries the whole effect, so it is the first thing to replace with a
# measurement. Free GLS keeps its own loss and its synthesis in l03_gls; this
# file owns only the loss of the marked form.
parts: tuple[Component, ...] = (
    SuccinylMark(enzyme=gls_sites, donor=succinyl, marked=marked,
                 free=coa).named("l03b_gls_kga_succinylation"),
    Desuccinylation(enzyme=sirt5, marked=marked, restored=gls_sites, donor=nad,
                    nicotinamide=nam, product=ribose).named("l03b_sirt5_gls_kga_desuccinylation"),
    Access(pool=marked).named("l03b_succinylated_gls_kga_access"),
    degradation(marked, 0.2 / T, source="Assumed fourfold loss over free GLS; see the note above."),
)
# Illustrative comparison: raise matrix succinyl-CoA and follow glutamate and
# ammonium from l03_gls, then repeat with SIRT5 absent. Marked chains count
# toward the GLS balance. Not run here.
start: dict[Stock, Quantity] = {marked: 0 * U, ribose: 0 * U}
