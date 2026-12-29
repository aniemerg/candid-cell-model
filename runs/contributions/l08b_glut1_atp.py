"""Cytosolic ATP occupies GLUT1 and takes it out of the conducting cohort.

Reactome R-HSA-450088 "GLUT1 tetramer binds 4xATP" (human release 99,
Cellular hexose transport). l08_glut1 builds the GLUT1 carrier, its ER and
Golgi transit states and symmetric transport at every stage, with no
nucleotide regulation. This is the binding step, and it is the one place in
that module where a shared metabolic quantity reaches back into glucose
entry.

Measured: the event's reference PMID 17635959 (Blodgett et al., J Gen
Physiol 2007, human erythrocyte GLUT1) is the structural basis of GLUT1
inhibition by cytoplasmic ATP; with the earlier Carruthers work it
establishes that ATP binds the transporter at a cytoplasmic site and
inhibits sugar transport without being hydrolysed. That last point sets the
accounting here: the nucleotide is bound and returned, never spent, so no
ADP and no Pi are formed and the cell's phosphate balance is untouched.
Four per tetramer is the event's stoichiometry; l08_glut1 counts surface
transporter equivalents rather than tetramers, as its own source note says,
so one ATP per equivalent reproduces four per tetramer at that scale.

Assumed, replaceable, and the main simplification. The ATP-occupied cohort
is given no transport at all, so occupancy removes carriers from the
conducting pool in l08_glut1. The measured effect is a reduction in
transport, not its abolition, so this overstates what one bound nucleotide
does while the occupancy fraction carries the behaviour. The faithful
replacement is a second ConstitutiveGlucose instance on the bound cohort at
a reduced turnover, which this module deliberately does not add because the
reduction factor is not taken from the cited work. Association and
dissociation are set to 1/(U T) and 1/T, so half the cohort is occupied near
1 U free ATP; that is an assumed scale chosen against the cell's ATP pool in
U, with no mapping from the reported millimolar ATP dependence.

What changes and what another component sees. Free cytosolic ATP falls while
the occupied cohort grows, on the shared pool l10_exchange declares, so every
other ATP consumer competes with this sequestration under that pool's
existing policy -- the Na/K pump of l10_nak, the gastric and non-gastric H/K
pumps, SERCA, and the kinases. In the other direction, and this is the point
of the step, a cell that is ATP-replete carries less surface GLUT1 in the
conducting state, so glucose entry falls and the hexokinase route that
l08_glut1 feeds sees less substrate; as ATP is drawn down the carriers are
released again. No nucleotide is destroyed by this route and the carrier is
returned intact, so the GLUT1 protein balance of l08_glut1, including its
retired surface cohort, still closes. ATP sequestration is also only
meaningful against the shared pool's own scale: 2.08e4 SLC2A1 copies per
primary human hepatocyte (Niu et al., PMID 35579278, EV2 Tab3) is far below
cellular ATP, so in a real cell this binds a negligible fraction of the
nucleotide and the effect runs almost entirely through the carrier state,
not through ATP depletion. The U scale here does not preserve that ratio,
which is why the carrier-state leg is the one to read.

Left out rather than set to zero: the AMP and ADP competition at the same
site, the sugar-dependence of nucleotide binding, and the tetramer-to-dimer
equilibrium that the Carruthers work ties to the same regulation.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l08_glut1 import carrier
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NucleotideOccupancy(Component):
    source = (
        "R-HSA-450088 for the binding and its four-per-tetramer "
        "stoichiometry, read as one per surface transporter equivalent on "
        "the l08_glut1 scale. PMID 17635959 for a cytoplasmic ATP site that "
        "inhibits transport without hydrolysis, so the nucleotide is "
        "returned whole and no ADP or Pi is formed. Assumed 1/(U T) "
        "association and 1/T dissociation, giving half occupancy near 1 U "
        "free ATP; no mapping from the reported millimolar dependence. "
        "Magnesium, the sugar-dependence of binding and competing "
        "nucleotides are left out."
    )
    free: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=association * free * atp,
        per_cycle=[spend(1, free), spend(1, atp), form(1, occupied)],
        publish_extent=True,
    )
    release = cycle(
        rate=dissociation * occupied,
        per_cycle=[spend(1, occupied), form(1, free), form(1, atp)],
        publish_extent=True,
    )


occupied = cell.stock(cytosol, "surface_glut1_atp", U)
route = NucleotideOccupancy(free=carrier, atp=atp_c, occupied=occupied).named(
    "l08b_glut1_atp_occupancy"
)
# `occupied` is drawn only by `release`, so it needs no policy. The surface
# carrier is now drawn by this binding and by the retirement in l08_glut1 at
# once, so its single policy is added there, with its declaration. Cytosolic
# ATP keeps the one policy its owner gives it.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {occupied: 0 * U}
