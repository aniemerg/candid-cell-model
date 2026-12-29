"""A WNT3A pulse consumes one palmitoleoyl donor per modified client.

R03 Q9H237 GO:1990698, RHEA:45336 row 678886. Human PORCN cryo-EM
(PMID 35831507) places donor access on the cytosolic side and WNT3A
on the luminal side. Use the same ER state labels as l11_copii. Hold
the input client cohort fixed and vary palmitoleoyl-CoA independently
of saturated fatty acyl donors. Follow free CoA and occupied coat slots.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l01_naa80 import coa
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WntProcessing(Component):
    source = (
        "PMID 34315898, 2.2 angstrom human WLS-WNT3A structure. "
        "Require lipidation before effective 1:1 capture. Assume 1 T "
        "waits at unit partners, comparable with COPII capture. Lump "
        "post-Golgi transit, client release and WLS return over 2 T. "
        "The traced share, 0 unless set, leaves WLS at the surface "
        "instead, for endocytosis and retromer return in "
        "l11_wls_endocytosis. Client release is the same on both paths."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    escort: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    traced = parameter(0, within=(0, 1))
    transfer = cycle(
        rate=activity * enzyme * substrate * donor,
        per_cycle=[spend(1, substrate), spend(1, donor), form(1, free), form(1, modified)],
        publish_extent=True,
    )
    capture = cycle(rate=binding * modified * escort,
                    per_cycle=[spend(1, modified), spend(1, escort), form(1, ready)])
    deliver = cycle(rate=transit * (1 - traced) * arrived,
                    per_cycle=[spend(1, arrived), form(1, outside), form(1, escort)])


active = cell.stock(cytosol, "er_active_porcn", U)
substrate = cell.stock(cytosol, "er_wnt3a", U)
donor = cell.stock(cytosol, "palmitoleoyl_coa", U)
modified = cell.stock(cytosol, "er_palmitoleoyl_wnt3a", U)
escort = cell.stock(cytosol, "er_wls", U)
ready = cell.stock(cytosol, "wls_wnt3a", U)
loaded = cell.stock(cytosol, "copii_wls_wnt3a", U)
outbound = cell.stock(cytosol, "outbound_wls_wnt3a", U)
arrived = cell.stock(cytosol, "golgi_wls_wnt3a", U)
outside = cell.stock(cytosol, "secreted_wnt3a", U)
processing = WntProcessing(enzyme=active, substrate=substrate, donor=donor, free=coa,
                           modified=modified, escort=escort, ready=ready, arrived=arrived,
                           outside=outside)
export = coat.Budding(cargo=ready, capacity=coat.free, loaded=loaded, outbound=outbound,
                      arrived=arrived).named("wnt3a_export")
supply = synthesis(active, 0.05 * U / T, source="Balanced PORCN delivery at 1 U.")
loss = degradation(active, 0.05 / T, source="Assume 20 T functional lifetime.")
# Release with WLS return here and exosome sorting in l11_wls_exosome both draw on arrivals.
parts: tuple[Component, ...] = (processing, export, supply, loss,
                                Access(pool=arrived).named("golgi_wls_wnt3a_access"))
# One optional donor pulse. Half as much WLS as client makes reuse relevant.
start: dict[Stock, Quantity] = {
    active: 1 * U, substrate: 1 * U, donor: 0 * U, modified: 0 * U, escort: 0.5 * U,
    ready: 0 * U, loaded: 0 * U, outbound: 0 * U, arrived: 0 * U, outside: 0 * U,
}
