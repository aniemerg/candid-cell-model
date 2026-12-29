"""R-HSA-5626681. PMID 21725307 identifies TCTN1, TMEM67
and TMEM216 in a mammalian transition-zone complex. Select one
TCTN1 opportunity at a mature basal body and one mobile apical
TMEM67 per scaffold equivalent. Assume this assembly precedes
TMEM216 binding. The order and effective ratio are illustrative,
without inferring direct binary contact or a universal requirement.

Replace initial tectonic_zone_sites with equal free partners. Vary
available FLNA and compare TMEM216 capture and TULP3 cargo entry.
Count one TMEM67 in both unoccupied and occupied zone sites plus
each free and FLNA-bound molecule. Assume stable closed cohorts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_tmem216 import scaffold
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tmem67 import apical
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ZoneScaffold(Component):
    source = "Borrow TMEM67-FLNA unit encounter and 2 T residence. TMEM216 protects occupied sites."
    tectonic: Stock = reads_amount(U)
    meckelin: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=on * tectonic * meckelin,
                    per_cycle=[move(1, tectonic, assembled), spend(1, meckelin)], publish_extent=True)
    release = cycle(rate=off * assembled, per_cycle=[move(1, assembled, tectonic), form(1, meckelin)])


tectonic = cell.stock(cytosol, "transition_zone_free_tctn1", U)
parts: tuple[Component, ...] = (
    ZoneScaffold(tectonic=tectonic, meckelin=apical, assembled=scaffold),
    Access(pool=apical).named("apical_meckelin_access"),
    Access(pool=scaffold).named("tectonic_site_access"),
)
start: dict[Stock, Quantity] = {tectonic: 0 * U}
