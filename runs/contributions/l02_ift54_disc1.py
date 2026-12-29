"""Q8TDR0 IFT54 (TRAF3IP1). Its cargo here is DISC1, which it holds on
the microtubule lattice and so keeps off the centrosome.

UniProt's function lead for IFT54 is that it recruits TRAF3 and DISC1
to the microtubules, from PMID 26487268 with the older TRAF3 reports
PMIDs 10791955 and 12812986 behind the first partner. GO:0030991
places it in intraciliary transport particle A by IDA (PMID 26980730)
and the microtubule binding term is IEA.

DISC1 is the partner this cell has. Coded here: a free IFT54 takes one
microtubule equivalent of l06_ift74, and the lattice-bound IFT54 then
holds one cytoplasmic free DISC1 of l01_disc1_pcnt, releasing in
reverse order, the arrangement l12_pcnt_nin uses for its own stacked
contacts.

Where the cargo enters and leaves, and what responds: DISC1 enters
from the free cytoplasmic pool that l01_disc1_pcnt docks on
pericentrin, and leaves back to it. So IFT54 competes with pericentrin
for DISC1, and through that with the NDEL1 hold of l02_disc1_ndel1,
which only a docked DISC1 can make: more IFT54 means fewer docked
DISC1, fewer anchored polymer ends at the centrosome and less NDEL1
held there, which in turn leaves more NDEL1 for LIS1 and for keeping
katanin p60 out of the nucleus. What else is exchanged is one
microtubule equivalent per bound IFT54, taken from the pool every
anchoring and growth route in the cell draws on and returned on
release. The free DISC1 pool had one consumer and now has two, so its
one policy is added in its owner's file.

Not coded: TRAF3, which this cell does not have, so that half of the
function lead is unknown here rather than absent; and IFT54's own
membership of IFT-A, which would place it in the trains of l01_ift140
and needs that module's agreement about what an IFT-A unit contains.
Assumed: one DISC1 and one microtubule equivalent per IFT54, 1/(U T)
encounters and 2 T residence, the values its neighbours use, and a
20 T free lifetime. Nothing measured. IFT54 is absent by default.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_disc1_pcnt import disc1
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LatticeRecruitment(BAF45Binding):
    source = (
        "PMID 26487268 and the UniProt function lead: IFT54 recruits "
        "DISC1 to microtubules. Assume one partner per contact, "
        "1/(U T) association and 2 T residence, the values the "
        "centrosomal and lattice contacts of this cell borrow, with "
        "reverse-order release. No affinity reported."
    )


ift54, lattice, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_ift54", "lattice_ift54", "lattice_ift54_disc1",
))
parts: tuple[Component, ...] = (
    Access(pool=ift54).named("l02_available_ift54_access"),
    Access(pool=lattice).named("l02_lattice_ift54_access"),
    LatticeRecruitment(scaffold=ift54, partner=polymer, assembled=lattice).named("l02_ift54_lattice"),
    LatticeRecruitment(scaffold=lattice, partner=disc1, assembled=held).named("l02_ift54_disc1_hold"),
    synthesis(ift54, 0 * U / T, source="Conditional cytoplasmic IFT54 cohort. Assumed."),
    degradation(ift54, 0.05 / T, source="Assume a 20 T free lifetime. Not measured."),
)
# Lattice counts one IFT54 and one microtubule equivalent; held adds one
# DISC1. Vary IFT54 at matched pericentrin sites and compare docked
# DISC1, anchored ends and the NDEL1 held at the centrosome.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
