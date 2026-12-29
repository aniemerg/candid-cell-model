"""Divert long afadin to a JAM-A/ZO-2 Rap2C exchange complex.

P55196, PMID 23885123 supports a JAM-A, ZO-2, afadin and PDZ-GEF1
assembly promoting Rap2C activation in epithelial cells. Select JAM-A
for the l01_pard3 sites. Assume one mobile ZO-2, long afadin and
PDZ-GEF1 per site. Test spatial partition from nectin and PAR3 without
asserting direct competition for the same molecular interfaces.

Compare actin tethers, PAR3 recruitment and nuclear YAP delivery at
fixed partner totals as JAM sites vary. Count both intermediates and
the active state toward JAM and ZO-2, the latter two toward afadin.
Each Rap2C carries one guanine nucleotide throughout exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_afadin import long
from runs.contributions.l01_pard3 import available
from runs.contributions.l01_tjp2 import mobile
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JamRecruitment(Component):
    source = "Assume ordered recruitment and reversal with the ZO-2 unit binding and 2 T dwell."
    site: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=bind * site * partner,
                    per_cycle=[move(1, site, occupied), spend(1, partner)])
    detach = cycle(rate=off * occupied,
                   per_cycle=[move(1, occupied, site), form(1, partner)])


class Rap2cExchange(Component):
    source = (
        "Only recruited GEF contributes. Borrow RhoA unit donor "
        "exchange scale in the dilute limit. End before hydrolysis."
    )
    active: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=rate * active * off * donor,
                 per_cycle=[move(1, off, on), move(1, donor, released)], publish_extent=True)


pair, triple, gef, active, off, on = (cell.stock(cytosol, name, U) for name in
    ("jam_tjp2", "jam_tjp2_afdn", "pdz_gef1", "jam_tjp2_afdn_rapgef2", "rap2c_gdp", "rap2c_gtp"))
parts: tuple[Component, ...] = (
    JamRecruitment(site=available, partner=mobile, occupied=pair).named("jam_zo2"),
    JamRecruitment(site=pair, partner=long, occupied=triple).named("jam_afadin"),
    JamRecruitment(site=triple, partner=gef, occupied=active).named("jam_gef"),
    *(Access(pool=s).named("jam_access_" + s.key.replace(".", "_")) for s in (available, long, pair, triple, gef)),
    Rap2cExchange(active=active, off=off, on=on, donor=gtp, released=gdp),
    synthesis(gef, 0 * U / T, source="Optional epithelial pulse."),
    degradation(gef, 0.1 / T, source="Borrow 10 T free FGD5 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, triple, gef, active, off, on)}
