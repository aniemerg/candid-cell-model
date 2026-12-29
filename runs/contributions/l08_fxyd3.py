"""Q14802. PMID 17077088, human FXYD3 isoforms with Na/K
ATPase in oocytes. Short form decreases apparent affinity for
both ions. Long form increases Na affinity. Select a negative
voltage where its K effect is neglected. Use an optional epithelial
alpha1beta1 cohort, without displacing existing FXYD6 or FXYD1.
Omit the oocyte chloride current of uncertain molecular origin.

Replace long by short at fixed total FXYD3 and available cores.
Compare sodium-linked amino acid uptake and ATP consumption.
Each occupied core holds one regulator. Each ATP hydrolysis
exports three Na and imports two K. Closed membrane cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l10_nak as nak
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PumpContact(TransContact):
    source = "Assume equal 1/(U T) effective capture and 2 T residence for each isoform."


class EpithelialPump(Component):
    source = (
        "Borrow reference 3 U cytosolic Na and 2 U bath K as midpoints, "
        "Hill slopes two and one. Assume 25% midpoint shifts and equal "
        "maximum rates, set for 0.1 U/T per U bare pump at reference "
        "ions and unit ATP, following l10_nak."
    )
    bare: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(0.4 / (U * T), nonnegative=True)
    shift = parameter(0.25, within=(0, 0.9))
    _na = ni * ni
    _ref = 3 * U
    _weak = _ref * (1 + shift)
    _strong = _ref * (1 - shift)
    _base = bare * _na / (_na + _ref * _ref)
    _long = long * _na / (_na + _strong * _strong)
    _short = short * _na / (_na + _weak * _weak)
    _capacity = ((_base + _long) * ko / (ko + 2 * U)
                 + _short * ko / (ko + 2 * U * (1 + shift)))
    pump = cycle(rate=k * atp * _capacity,
                 per_cycle=[move(3, ni, no), move(2, ko, ki), move(1, atp, adp), form(1, pi)],
                 publish_extent=True)


core, short, long, bound_s, bound_l = (cell.stock(cytosol, name, U) for name in (
    "epithelial_surface_atp1a1_atp1b1", "short_fxyd3", "long_fxyd3",
    "atp1a1_atp1b1_short_fxyd3", "atp1a1_atp1b1_long_fxyd3",
))
parts: tuple[Component, ...] = (
    Access(pool=core).named("epithelial_pump_access"),
    PumpContact(receptor=core, sites=short, occupied=bound_s).named("short_fxyd3_contact"),
    PumpContact(receptor=core, sites=long, occupied=bound_l).named("long_fxyd3_contact"),
    EpithelialPump(bare=core, short=bound_s, long=bound_l, ni=nak.sodium_in, no=nak.sodium_out,
                   ki=nak.potassium_in, ko=nak.potassium_out, atp=nak.atp_c, adp=nak.adp_c, pi=nak.phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (core, short, long, bound_s, bound_l)}
