"""ATP-dependent KIF18A arrival and temporary terminal protection.

Q8NI77. PMID 20153196 reports suppression of plus-end dynamics
without destabilization. Resolve that regime separately from dimer
removal reported in PMID 17346968. In a mitotic pulse use growing
kinetochore ends for l01_nav3.end. Reserve one terminal dimer from
turnover during motor residence. This approximates reduced exchange,
without predicting growth velocity or chromosome motion.

At equal end and lattice availability vary KIF18A, comparing ATP
demand and polymer accessible for KIF11. Each occupied end holds one
active motor equivalent and one dimer. In the alternate shortening
regime compare soluble GDP-dimer return and GTP exchange. Include
the terminal dimer in exactly one of polymer, held or released.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_nav3 import end
from runs.contributions.l01_tbcb import resting
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class KinetochoreTip(Component):
    source = (
        "Assume one terminal advance per capture spending one ATP "
        "with buffered water. Ignore earlier travel. Assume 1 T arrival "
        "at unit inputs and 2 T residence, twice NAV3."
    )
    motor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    step = parameter(1 / (U * U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    arrive = cycle(rate=step * motor * site * lattice * atp,
                   per_cycle=[move(1, site, held), spend(1, motor), spend(1, lattice),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)
    leave = cycle(rate=off * held, per_cycle=[move(1, held, site), form(1, motor), form(1, lattice)])


class Kif18Shortening(Component):
    source = (
        "PMID 17346968, recombinant human KIF18A shortening. "
        "Use zero in the suppression-only regime of PMID 20153196. "
        "Compare 0.5/T, matching spontaneous motor departure for "
        "equal exit probabilities. Assume one terminal dimer leaves "
        "with motor departure after the already charged step, exposing "
        "the next end. Select GDP lattice with prior hydrolysis implicit. "
        "No length distribution inferred from polymer amount."
    )
    occupied: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    shortening = parameter(0 / T, nonnegative=True)
    shed = cycle(rate=shortening * occupied,
                 per_cycle=[move(1, occupied, vacant), form(1, released), form(1, dimer)],
                 publish_extent=True)


motor = cell.stock(cytosol, "active_kif18a_motor", U)
held = cell.stock(cytosol, "kif18a_kinetochore_tip", U)
parts: tuple[Component, ...] = (
    Access(pool=end).named("growing_plus_end_access"),
    Access(pool=motor).named("kif18a_access"),
    Access(pool=held).named("kif18a_departure_access"),
    Kif18Shortening(occupied=held, vacant=end, released=motor, dimer=resting),
    synthesis(motor, 0 * U / T, source="Optional mitotic motor pulse."),
    degradation(motor, 0.05 / T, source="Borrow KIF18B free lifetime of 20 T."),
    KinetochoreTip(motor=motor, site=end, lattice=polymer, held=held, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {motor: 0 * U, held: 0 * U}
