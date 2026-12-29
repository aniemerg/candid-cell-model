"""P08670. doi:10.1038/s41594-024-01261-2 resolves five protofibrils
and forty chains in a human vimentin filament cross-section. Use ten
tetramer equivalents as one mature segment budget, with one accessible
plectin site assumed per segment. PMID 8688558 supports plectin
redistribution in mitosis. Reuse the vacated site after release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_gfap_plec import linker
from runs.contributions.l01_plec import vacant
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_linc import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MesenchymalLinkage(Component):
    source = (
        "Lump lateral assembly and annealing into stable segment gain "
        "with a 2 T assembly time. No ten-body collision inferred. "
        "Borrow glial contact capture of 1/(U T). Treat the filament "
        "as stable over the anchoring pulse and keep phospho-plectin "
        "unavailable for rebinding."
    )
    tetramers: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    assembly = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    mature = cycle(rate=assembly * tetramers / 10,
                   per_cycle=[spend(10, tetramers), form(1, sites)])
    couple = cycle(rate=capture * sites * free,
                   per_cycle=[move(1, sites, linked), spend(1, free)], publish_extent=True)


tetramers = cell.stock(cytosol, "soluble_vimentin_tetramers", U)
parts: tuple[Component, ...] = (
    Access(pool=linker).named("free_plectin_access"),
    MesenchymalLinkage(tetramers=tetramers, sites=vacant, free=linker, linked=mobile),
)
# Start without preloaded IF-plectin, GFAP or beta4 engagement. Compare
# LINC anchoring at matched free plectin. Count ten tetramers per vacant,
# mobile, actin-associated or nuclear-anchored contact.
start: dict[Stock, Quantity] = {tetramers: 0 * U}
