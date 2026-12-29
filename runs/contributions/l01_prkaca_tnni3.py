"""R-HSA-5617179. PRKACA lowers calcium sensitivity of cardiac units.

Resolve the Ser23/24 pair as counts without site order. PMID 8797800
reports a 0.36 pCa50 decrease in myosin S1 binding to reconstituted
bisphosphorylated thin filaments. Apply this as a sensitivity scenario
only to the double form by multiplying calcium release by 10**0.36
at fixed capture. Assume unchanged single-mark response, calcium-free
modification and no concurrent PAK3 or TNNI3K marks during this pulse.

At matched ATP and thin units vary PKIG and compare calcium occupancy,
summed cardiac motor demand and PLN modification. Each open form holds
one regulatory calcium. Count one or two phosphate equivalents per
modified unit in addition to the shared underlying filament constituents.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_cardiac import CardiacGate, CardiacMotor, blocked, calcium, heads
from runs.contributions.l03_pkig import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TroponinPair(Component):
    source = (
        "Share a 1/T illustrative PRKACA turnover across the two "
        "forms with 1 U midpoints. At 1 U ATP and one 1 U substrate "
        "match PLN's 0.25/T scale. Other kinase targets compete for "
        "ATP only. Borrow l12_tnni3 4 T phosphatase dwell per mark."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    erase = parameter(0.25 / T, nonnegative=True)
    hazard = turnover * kinase * atp / (1 * U + atp) / (1 * U + plain + first)
    prime = cycle(rate=hazard * plain, per_cycle=[move(1, plain, first), move(1, atp, adp)])
    complete = cycle(rate=hazard * first, publish_extent=True,
                     per_cycle=[move(1, first, second), move(1, atp, adp)])
    partial = cycle(rate=erase * second, per_cycle=[move(1, second, first), form(1, pi)])
    reset = cycle(rate=erase * first, per_cycle=[move(1, first, plain), form(1, pi)])


one, two, ca_one, ca_two = states = tuple(cell.stock(cytosol, "prkaca_tnni3_" + name, U)
                                         for name in ("1p", "2p", "1p_ca", "2p_ca"))
parts: tuple[Component, ...] = (
    TroponinPair(kinase=active, plain=blocked, first=one, second=two,
                 atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=one).named("pka_tnni3_single_access"),
    Access(pool=two).named("pka_tnni3_double_access"),
    CardiacGate(calcium=calcium, closed=one, permissive=ca_one).named("pka_tnni3_first_gate"),
    CardiacGate(calcium=calcium, closed=two, permissive=ca_two,
                release=2.29087 / T).named("pka_tnni3_second_gate"),
    CardiacMotor(units=ca_one, heads=heads, atp=atp_c, adp=adp_c).named("pka_tnni3_first_motor"),
    CardiacMotor(units=ca_two, heads=heads, atp=atp_c, adp=adp_c).named("pka_tnni3_second_motor"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
