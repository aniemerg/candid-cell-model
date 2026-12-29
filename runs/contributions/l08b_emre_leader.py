"""Clear the EMRE presequence that proSMDT1 processing leaves in the matrix.

Reactome R-HSA-8949649 "PMPCA:PMPCB cleaves the transit peptide of proSMDT1"
(human release 99, Processing of SMDT1) is already implemented: l03_maip1
has MPP load the MAIP1-protected precursor and release mature EMRE plus the
cleaved leader, returning both MAIP1 and MPP, and l03_smdt1 carries the
m-AAA removal of unassembled mature EMRE. The distinct step added here is
the fate of the released transit peptide, which nothing read.

The eligible substrate reaching the next stage. l03_maip1 writes every
cleaved EMRE presequence into `released_emre_leader` and no component
consumes it, so it grows without limit for as long as proSMDT1 is processed.
That is the same fault the matrix_delivery helper in l03_tfam_import already
repaired for the cargoes it creates, but l03_maip1 builds its own processing
chain and was not covered. PITRM1 is the matrix presequence peptidase
(PMID 19962426, EXP evidence for metallopeptidase activity on presequences),
and l03_pitrm1 already digests the COX4I1 and ATP5F1B leaders with the same
shared enzyme pool. Giving the EMRE leader that clearance puts it on the one
protease cohort, so it competes with the other leaders through enzyme
abundance: a large EMRE backlog now draws on the same `active_pitrm1` that
the COX4I1 and ATP5F1B routes need, and MAIP1 supply in l03_maip1 becomes
visible downstream as peptidase load rather than as an unbounded stock.

Reused, not re-derived: the LeaderClearance component and its borrowed 1/T
turnover and 1 U half-saturation come from l03_tfam_import, which took them
from l03_pitrm1; zinc and hydrolytic water are buffered there. Fragments are
counted in parent-chain equivalents, as in both of those modules, so one
digested leader is one unit and no amino acid composition is implied.

One accounting consequence to note for anyone reading l03_maip1: its comment
says leaders count mature chains including later m-AAA losses. With
clearance in place, `released_emre_leader` is a standing amount rather than
a cumulative counter. The cumulative total is now the published extent of
the digest flow below plus the standing leader, and the equivalents in
`digested_emre_leader_equivalents` are themselves cumulative, since nothing
consumes fragments yet. Peptide export and further hydrolysis to amino acids
are left out rather than set to zero, as in l03_pitrm1.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_maip1 import leader
from runs.contributions.l03_pitrm1 import active as pitrm1
from runs.contributions.l03_tfam_import import LeaderClearance
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell

fragments = cell.stock(matrix, "digested_emre_leader_equivalents", U)
# `released_emre_leader` is declared and started in l03_maip1 and is drawn
# only by this digest, so it keeps its single owner there and needs no
# allocation policy. `active_pitrm1` is read as a retained catalyst by every
# LeaderClearance instance, so this adds no draw on it either.
parts: tuple[Component, ...] = (
    LeaderClearance(protease=pitrm1, leader=leader, fragments=fragments).named(
        "emre_leader_clearance"
    ),
)
start: dict[Stock, Quantity] = {fragments: 0 * U}
