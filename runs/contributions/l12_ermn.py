"""Q8TAM6, PMIDs 16421295 and 20934411 support localization to
actin-rich processes and an actin-binding region required for
morphological effects. Model a differentiated oligodendrocyte
cortical pulse. Test a limiting case of protection from destrin
during residence. Compare exposed polymer and ACTB monomer return
at equal starting filament with varied ermin. Count bound as both
one ERMN and one polymerized ACTB equivalent. No new actin supply.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.destinations import filament
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ErminContact(BAF45Binding):
    source = (
        "Assume one local actin contact per ermin without direct "
        "competition for a defined destrin epitope. Borrow ezrin "
        "1/(U T) encounter and 2 T residence. No bundling or "
        "change in intrinsic polymerization kinetics inferred."
    )


free = cell.stock(cytosol, "free_ermn", U)
bound = cell.stock(cytosol, "ermn_filament_contact", U)
parts: tuple[Component, ...] = (
    ErminContact(scaffold=filament, partner=free, assembled=bound),
    Access(pool=free).named("ermn_access"),
    synthesis(free, 0 * U / T, source="Optional mature oligodendrocyte ERMN supply."),
    degradation(free, 0.05 / T, source="Assume mean unbound lifetime ten contact residences."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
