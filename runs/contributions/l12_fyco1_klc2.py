"""Q9BQS8. FYCO1 takes kinesin-1 from protrudin and the endosome moves.

PMID 25855459 (Raiborg et al., Nature 2015;520:234-238, human and rat
cell lines) carries this signed edge and names the step: protrudin forms
ER contact sites with late endosomes where RAB7 and PtdIns(3)P are both
present, kinesin-1 is transferred from protrudin to FYCO1, the motor
adaptor on those endosomes, and repeated contacts drive
microtubule-dependent movement of the endosomes to the cell periphery,
where synaptotagmin-VII-dependent fusion with the plasma membrane
extends protrusions and neurites. The abstract names kinesin-1 rather
than KLC2 and gives no motif, affinity or rate, so the light-chain
contact that the edge is recorded against is not resolved here, unknown
and not zero; what is implemented is the handoff the record shows.

What is built on. The donor half is already here: l01_protrudin_kif5a
holds perinuclear protrudin units, loads one KIF5A dimer per unit from
the shared motor pool of l01_kif5a, and steps the unit to the periphery
with one ATP. FYCO1 was absent. This module adds the late-endosomal
FYCO1 cohort, lets a motor-bearing protrudin unit hand its kinesin-1 to
FYCO1 and return to the perinuclear pool, moves the FYCO1-bearing
endosome to the periphery on one ATP with the motor released, and brings
peripheral endosomes back slowly.

What changes for a downstream partner of FYCO1. Each handoff takes one
protrudin_kif5a unit out of the pool that l01_protrudin_kif5a steps, so
protrudin's own peripheral delivery falls as FYCO1 rises, which is the
transfer the record reports rather than a parallel route; the KIF5A
dimer is held while the endosome travels and then returns to the pool
that the GABARAP and GABA-A receptor deliveries of l01_kif5a draw on;
and each trip spends one pooled ATP equivalent.

Limits. The light chain is not separately debited, because the protrudin
route this motor comes from counts KIF5A dimers only and debiting KLC2
here would double-count the same motor; RAB7 and PtdIns(3)P mark the
contact site in the record but are not required inputs here, since this
cell has no late-endosomal RAB7-and-PtdIns(3)P state to read, so the
contact is implicit in the handoff; and the synaptotagmin-VII fusion and
the neurite outgrowth that follow are not represented, as this cell
tracks no position or protrusion. The slow return absorbs retrograde
transport and endosome maturation, which are not resolved.

Values. Measured in the source: the transfer of kinesin-1 from protrudin
to FYCO1, the microtubule dependence of the movement, and the
requirement of both adaptors for outgrowth. Not in it: any rate,
affinity or copy number. Borrowed, all from l01_protrudin_kif5a so the
two adaptors compete on equal terms: 1/(U T) encounter at unit inputs
for the handoff, 1/(U T) stepping with one ATP per trip, and a 0.25/T
return of peripheral units. Assumed: one FYCO1 per endosome and one
motor per FYCO1, and an effective FYCO1 cohort off by default, since no
Translation in this cell makes FYCO1 and the endosomal amount is
unknown, not zero. The hepatocyte total of 1.05e+04 copies/cell for KLC2
(PMID 35579278 EV2 Tab3 row 8894) is not converted: the light chain is
not a tracked input here and a whole-cell liver count sets no endosomal U.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_kif5a import motor
from runs.contributions.l01_protrudin_kif5a import carrier, waiting
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MotorHandoff(Component):
    """Kinesin-1 passing from a protrudin unit to endosomal FYCO1.

    The donor unit holds one protrudin and one KIF5A dimer, so the
    handoff returns the protrudin unit to the perinuclear pool and
    carries the motor onto FYCO1. Borrow the 1/(U T) encounter,
    1/(U T) stepping with one ATP, and 0.25/T return of
    l01_protrudin_kif5a, so protrudin and FYCO1 compete on equal
    terms. One FYCO1 per endosome and one motor per FYCO1 assumed.
    The motor is released when the endosome arrives, as in the
    protrudin route, and the peripheral unit returns slowly.
    """
    source = __doc__
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    stepping = parameter(1 / (U * T), nonnegative=True)
    retrieval = parameter(0.25 / T, nonnegative=True)
    handoff = cycle(rate=transfer * donor * adaptor,
                    per_cycle=[move(1, adaptor, loaded), spend(1, donor), form(1, released)],
                    publish_extent=True)
    deliver = cycle(rate=stepping * loaded * atp,
                    per_cycle=[move(1, loaded, distal), form(1, free), move(1, atp, adp),
                               form(1, pi)], publish_extent=True)
    back = flow(source=distal, target=adaptor, rate=retrieval * distal, publish_total=True)


adaptor, loaded, distal = states = tuple(cell.stock(cytosol, name, U) for name in (
    "late_endosomal_fyco1", "fyco1_kif5a", "peripheral_fyco1_endosomes",
))
parts: tuple[Component, ...] = (
    MotorHandoff(donor=carrier, released=waiting, adaptor=adaptor, loaded=loaded, distal=distal,
                 free=motor, atp=atp_c, adp=adp_c, pi=phosphate_c).named("l12_fyco1_motor_handoff"),
    Access(pool=adaptor).named("l12_late_endosomal_fyco1_access"),
    Access(pool=loaded).named("l12_fyco1_kif5a_access"),
    synthesis(adaptor, 0 * U / T, source=(
        "Optional late-endosomal FYCO1 cohort, off by default. No Translation in "
        "this cell makes FYCO1 and the endosomal amount is unknown, not zero."
    )),
    degradation(adaptor, 0.05 / T, source=(
        "Assume a 20 T free adaptor lifetime, the convention for the other "
        "unsupplied cohorts here. Motor-bearing and peripheral units are protected."
    )),
)
# protrudin_kif5a keeps its one policy in l01_protrudin_kif5a, where
# stepping also spends it, and the KIF5A dimers keep kif5a_motoraccess.
# A loaded unit counts once toward FYCO1 and once toward KIF5A dimers.
# Compare peripheral FYCO1 endosomes, peripheral protrudin units and free
# KIF5A across the FYCO1 cohort at fixed protrudin and motor.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
