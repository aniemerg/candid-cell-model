"""Bridge cage-load and elemental units for a low-loading comparison.

Set l09_ferritin.iron to supply labile loads, or supply loaded cages and
let NCOA4 recover them. Compare changing empty cages at fixed import.
Here one load means two Fe atoms. The conserved Fe sum includes twice
(cages + labile loads), matrix iron, twice transferable clusters and four
per newly loaded METTL17. Ignore transport intermediates and oxygen.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l09_ferritin as f, l01_niaufx as isc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class IronPartition(Component):
    source = (
        "CPX-26673 Description and Complex properties, variable H:L. "
        "Do not sum roster maxima into a 46-mer. PMC6470027 in vitro "
        "phase I oxidation ~2 Fe per H site. Assume a 24-mer storing "
        "one such pair per shell in this tracer window, far below capacity. "
        "The catalytic H site remains in the loaded shell. Turnover of "
        "loaded shells belongs to l09_ferritin. Lump reduction and matrix "
        "entry into a competing mitoferrin-dependent transfer. Express "
        "import in load equivalents, without implying paired transport."
    )
    available: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    transporter: Stock = reads_amount(U)
    matrix_iron: Stock = reads_amount(U)
    # Equal initial hazards at unit shell and carrier supplies. Cap combined
    # mobilization at 2/T, matching nominal demand before one route depletes.
    capacity = parameter(2 / T, nonnegative=True)
    allocation = share(available, capacity=capacity * available, grant=proportional)
    empty_access = share(empty, capacity=capacity * empty, grant=proportional)
    oxidation = parameter(1 / (U * T), nonnegative=True)
    import_rate = parameter(1 / (U * T), nonnegative=True)
    store = cycle(rate=oxidation * available * empty,
                  per_cycle=[spend(1, available), spend(1, empty), form(1, loaded)],
                  publish_extent=True)
    deliver = cycle(rate=import_rate * transporter * available,
                    per_cycle=[spend(1, available), form(2, matrix_iron)], publish_extent=True)


empty = cell.stock(cytosol, "ft_hl_empty_shells", U)
carrier = cell.stock(cytosol, "mitoferrin_import_capacity", U)
partition = IronPartition(available=f.iron, empty=empty, loaded=f.cages,
                          transporter=carrier, matrix_iron=isc.iron)
# Effective cytosol-facing carrier capacity. Assume balanced 20 T lifetimes
# for unused shells and carrier. No second loss process for filled shells.
parts: tuple[Component, ...] = (
    partition,
    synthesis(empty, 0.05 * U / T, source="Assume net supply of assembled mixed shells."),
    degradation(empty, 0.05 / T, source="Assume slow loss of empty shells."),
    synthesis(carrier, 0.05 * U / T, source="Assume net arrival of active transporter."),
    degradation(carrier, 0.05 / T, source="Assume slow transporter retirement."),
)
start: dict[Stock, Quantity] = {empty: 1 * U, carrier: 1 * U}
