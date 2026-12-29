"""Compare new GLUT4 entry into storage at equal SLC2A4 translation.

With insulin available follow INSR-driven mobilization and glucose
exchange. Include nascent, COPII-bound, outbound, Golgi and retained
pools in the GLUT4 total. One carrier equivalent per translated chain,
one palmitate per new stored load, no deacylation during recycling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions import l11_copii as coat
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l06_insr import retained
from runs.contributions.l07_slc2a4rg import precursor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Glut4Sorting(Component):
    source = (
        "Q9NXF8 RHEA:36683. PMID 28057756 adipocyte DHHC7-dependent "
        "GLUT4 palmitoylation and insulin-dependent translocation. "
        "Assume rapid ER insertion, one COPII slot per chain, and one "
        "Golgi acylation sufficient to enter the retained pool. The "
        "timing relative to storage is hypothetical. Use ZDHHC21 "
        "unit-input transfer 1/T, buffered H+ and two precursor pools/T "
        "access for export alongside nascent chain retirement."
    )
    nascent: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(nascent, capacity=limit * nascent, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    acylate = cycle(rate=activity * enzyme * golgi * donor,
                    per_cycle=[move(1, golgi, stored), move(1, donor, released)], publish_extent=True)


active = cell.stock(cytosol, "golgi_active_zdhhc7", U)
loaded = cell.stock(cytosol, "copii_glut4", U)
outbound = cell.stock(cytosol, "outbound_glut4", U)
golgi = cell.stock(cytosol, "golgi_unmodified_glut4", U)
export = coat.Budding(cargo=precursor, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("glut4_export")
route = Glut4Sorting(nascent=precursor, enzyme=active, golgi=golgi, stored=retained, donor=acyl_c, released=coa)
supply = synthesis(active, 0 * U / T, source="Conditional adipocyte cohort.")
loss = degradation(active, 0.05 / T, source="Borrow ZDHHC21 20 T residence.")
parts: tuple[Component, ...] = (export, route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, loaded: 0 * U, outbound: 0 * U, golgi: 0 * U}
