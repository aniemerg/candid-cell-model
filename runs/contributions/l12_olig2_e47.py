"""OLIG2 takes E47 monomers that ATOH1 needs to pair with.

Q13516 (UniProtKB 2026_04) OLIG2: nucleus, cytoplasm; GO:1990837 enables
sequence-specific double-stranded DNA binding (IDA, PMID:28473536);
GO:0007423 involved_in sensory organ development (IBA); function lead
"required for oligodendrocyte and motor neuron specification in the spinal
cord, as well as for the development of somatic motor neurons".

The physical step. OLIG2 is a class B basic helix-loop-helix factor, and a
class B factor reaches an E-box as a heterodimer with a class A E protein,
E12 or E47 from TCF3; that dimerization requirement is the step behind the
DNA-binding assertion above, and it is the step coded here. The sensory
organ line is an ancestral inference with no experiment behind it, so
nothing in this module asserts that OLIG2 specifies a sensory cell type.
What it does instead is follow the changed partner. The free E47 monomer
pool of runs.contributions.l07_e47 is finite and already carries its one
access policy there; runs.contributions.l07_atoh1 pairs ATOH1 with the same
monomers, and only that pair drives the ATOH1 promoter's feedback state and
so its own message and protein. ATOH1 is the cell's sensory bHLH, so the
second mechanism this reaches is the ATOH1 autoregulatory loop: OLIG2 that
takes a monomer leaves fewer ATOH1-E47 pairs, less feedback-active
promoter, less ATOH1 message and less ATOH1 protein, and releasing OLIG2
hands the monomers back. The E47 homodimer and ID1-bound routes in that
module draw on the same pool and respond the same way.

Material and limits. One OLIG2 and one E47 monomer per heterodimer, both
returned whole on release; OLIG2 is counted across free and paired, and
the monomer across free, this pair, the ATOH1 pair, the homodimer and the
ID1 complex. No promoter contact is given to the OLIG2 heterodimer: the
entry's DNA-binding line is generic and names no target in this cell, so
asserting an E-box occupancy for it would invent a site. The dimer is
therefore a dead end here, which makes the modeled consequence the
withholding of the shared partner and nothing more. OLIG2's own
regulation, in particular the triple-serine phosphorylation that changes
its behavior, has no kinase assigned in this record and is left out rather
than set to zero.

Units and provenance. Measured: the DNA-binding assertion (IDA,
PMID:28473536) and, by it, the dimerization requirement that any class B
bHLH needs to reach DNA. Borrowed: the 1/(U T) contact and 2 T dwell of
BAF45Binding, which l07_atoh1 uses unchanged for the ATOH1-E47 pair, so
the two factors compete for the monomers on amount alone; and the 4 T free
lifetime that module assumes for a nuclear bHLH. Assumed: the effective
supply below, since OLIG2 has no transcript or Translation in this cell,
which that supply absorbs along with folding and nuclear import; and one
monomer per OLIG2. Supply starts at zero, so the default run is unchanged
and the comparison is what raises it.

Illustrative comparison, not a prediction. At a fixed ATOH1 pulse raise
OLIG2 supply from zero and compare the two heterodimer pools, the free
monomers, the ATOH1 feedback state and the ATOH1 message. Implemented and
parse-checked only; not imported, compiled or exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_e47 import chain as e47
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Olig2Contact(BAF45Binding):
    source = (
        "Class B bHLH factors reach an E-box with a class A partner, which "
        "is the step the IDA DNA-binding line rests on; no affinity, rate "
        "or stoichiometry for the OLIG2-E47 pair is in the record. Keep "
        "the 1/(U T) contact and 2 T dwell l07_atoh1 borrows for the other "
        "heterodimer on this pool, assume one monomer per OLIG2, and give "
        "the dimer no promoter contact, since the record names no target."
    )


free = cell.stock(nucleus, "olig2_free", U)
pair = cell.stock(nucleus, "olig2_e47", U)
# Owned here: the free OLIG2 pool, its one supply, its one loss and the one
# access policy it needs because the contact and the loss both spend it,
# declared with RemodelerAccess as the other nuclear pools in this
# neighborhood are. The E47 monomer pool keeps its declaration, starting
# amount and single policy in l07_e47 and gets none here.
parts: tuple[Component, ...] = (
    Olig2Contact(scaffold=free, partner=e47, assembled=pair).named("l12_olig2_e47_pair"),
    RemodelerAccess(pool=free).named("l12_olig2_free_access"),
    synthesis(free, 0 * U / T,
              source="Optional OLIG2 supply, absorbing translation, folding and nuclear import."),
    degradation(free, 0.25 / T, source="Borrowed 4 T free nuclear bHLH lifetime, as l07_atoh1 assumes."),
)
start: dict[Stock, Quantity] = {free: 0 * U, pair: 0 * U}
