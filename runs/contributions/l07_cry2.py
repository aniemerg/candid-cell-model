"""R-HSA-9925647. Resolve the CLOCK-driven CRY output as CRY2 on demand.

At fraction one interpret the existing translated cohort as rapidly
exchanging CRY2 with an accessible FAD pocket when free. At zero retain
the original family approximation. Intermediate settings assume constant
composition. SCF occupancy removes one repressor from PER assembly and
feedback before commitment, and returns it on dissociation. Include bound,
tagged, proteasome-held and processed clients in the CRY balance.

Mammalian CRY2–FBXL3 structure (doi:10.1038/nature11964) supports pocket
competition and PER exclusion. Do not require the CRY1 phosphosite or
merge this substrate into the separate phospho-CRY2 pulse. Assume peptide
and proteasome equivalents can merge after capture.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, reads_flow, spend
from runs.contributions import l07_clock as clock
from runs.contributions.l09_cry2 import occupied
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fbxl3 import CryRecognition, active
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import Degradation


class ClockCry2Recognition(CryRecognition):
    source = (
        "Borrow SCF-FBXL3 capture and donor transfer at 1/(U T), release "
        "at 0.5/T. Replace the same fraction of implicit protein loss."
    )
    background: Flow = reads_flow(U / T)
    fraction = parameter(0, within=(0, 1))
    retain = control(target=background, replace=(1 - fraction) * background.baseline)
    bind = cycle(
        rate=fraction * CryRecognition.encounter * CryRecognition.ligase * CryRecognition.client,
        per_cycle=[spend(1, CryRecognition.ligase), spend(1, CryRecognition.client),
                   form(1, CryRecognition.bound)],
    )


loss, = (p for p in clock.parts if isinstance(p, Degradation) and p.protein.key == clock.cry.key)
bound = cell.stock(nucleus, "scf_fbxl3_clock_cry2", U)
tagged = cell.stock(nucleus, "tagged_clock_cry2", U)
parts: tuple[Component, ...] = (
    ClockCry2Recognition(ligase=active, client=clock.cry, bound=bound, package=nuclear_donor,
                         tagged=tagged, background=loss.degrade),
    Access(pool=bound).named("clock_cry2_bound_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=occupied).named("deliver_clock_cry2"),
)
start: dict[Stock, Quantity] = {bound: 0 * U, tagged: 0 * U}
