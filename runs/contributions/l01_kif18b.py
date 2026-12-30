"""Mitotic EB1 entry into a KIF18B–MCAK depolymerizing assembly.

Q86Y91, PMID 21820309 reports KIF18B localization through EB1 and
KIF2C interaction in mitotic cells. Use an Aurora-permissive cohort
after nuclear envelope breakdown. Compare soluble tubulin and CLIP
access at fixed EB1 across KIF18B pulses. Count both contacts toward
EB1 and KIF18B, only the second toward KIF2C. Each removal returns
one dimer from existing polymer. Do not infer spindle length.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_mapre1 import eb1, polymer
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AstralMotor(Component):
    source = (
        "Borrow MAPRE1 1 T unit encounters, 1 T release and lattice "
        "proxy. Assume one competent motor set of each kind per EB1 "
        "dimer and ordered recruitment. Borrow KIF2A dilute activity "
        "and one effective ATP per dimer, omitting stepping costs."
    )
    eb: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    tip: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=bind * eb * motor * lattice / (1 * U + lattice),
                 per_cycle=[move(1, motor, tip), spend(1, eb)])
    leave = cycle(rate=off * tip, per_cycle=[move(1, tip, motor), form(1, eb)])
    pair = cycle(rate=bind * tip * partner, per_cycle=[move(1, tip, active), spend(1, partner)])
    split = cycle(rate=off * active, per_cycle=[move(1, active, tip), form(1, partner)])
    shorten = cycle(rate=activity * active * lattice * atp,
                    per_cycle=[move(1, lattice, soluble), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


motor, partner, tip, active = (cell.stock(cytosol, name, U) for name in
    ("mitotic_kif18b", "mitotic_kif2c", "eb1_kif18b", "eb1_kif18b_kif2c"))
parts: tuple[Component, ...] = (
    AstralMotor(eb=eb1, motor=motor, partner=partner, tip=tip, active=active,
                lattice=polymer, soluble=soluble, atp=atp_c, adp=adp_c, pi=phosphate_c),
    *(Access(pool=s).named("astral_access_" + s.key.replace(".", "_")) for s in (eb1, motor, partner, tip)),
    *(synthesis(s, 0 * U / T, source="Optional mitotic pulse.") for s in (motor, partner)),
    *(degradation(s, 0.05 / T, source="Match KIF2A free lifetime.") for s in (motor, partner)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (motor, partner, tip, active)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_kif2c = measured_lifetime("KIF2C", partner)
parts = life_kif2c.renew(parts)
start.update(life_kif2c.start)
