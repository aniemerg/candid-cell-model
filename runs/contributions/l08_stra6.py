"""MAR06628. Select RBP1 based on preferential CRBP-I coupling
in PMID 22815070. In an optional pigment epithelium pulse allow
efflux to external apo-RBP4 as well as influx to apo-RBP1.
PMC4409664 Fig 6D WT RBP4 binding Kd 59 nM supplies an illustrative
scale at 1 µM/external U. Assume equal apo and holo affinity,
no transthyretin restriction on the specified available fraction,
and rapid handoff without bulk import of RBP4.

Compare LRAT storage and RDH16 access at fixed total extracellular
RBP4 and varying occupancy. Count retinol once per occupied carrier
or ester, following released retinal separately. RBP1 and RBP4
totals are independently conserved by transfer. Use a closed bath,
without imposing hepatocyte protein turnover on secreted RBP4.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rbp1 import apo, bound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetinolExchange(Component):
    source = (
        "Assume 1/T maximal turnover per surface site as for unit LRAT, "
        "1 U inner midpoint and symmetric transfer with net inward "
        "drive provided by external loading and cytosolic trapping."
    )
    receptor: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    half = parameter(0.059 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * receptor / (half + full + empty) / (1 * U + free + loaded)
    import_retinol = cycle(rate=_rate * full * free,
                           per_cycle=[move(1, full, empty), move(1, free, loaded)], publish_extent=True)
    return_retinol = cycle(rate=_rate * empty * loaded,
                           per_cycle=[move(1, empty, full), move(1, loaded, free)], publish_extent=True)


active = cell.stock(cytosol, "surface_stra6_sites", U)
holo = cell.stock(cytosol, "outside_retinol_rbp4", U)
empty = cell.stock(cytosol, "outside_apo_rbp4", U)
parts: tuple[Component, ...] = (
    RetinolExchange(receptor=active, full=holo, empty=empty, free=apo, loaded=bound),
    Access(pool=apo).named("apo_rbp1_access"),
    synthesis(active, 0 * U / T, source="Optional mature STRA6 delivery."),
    degradation(active, 0.1 / T, source="Borrow LRAT 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, empty: 0 * U, holo: 0 * U}
