"""Follow LDLR through two tag transfers and commitment to lysosomal
sorting. Compare PCSK9 diversion and receptor recycling at fixed input.
Count one Ub on first, two on both extended and committed. Do not infer
loss of ubiquitin or receptor destruction from endocytosis alone.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l08_ldlr import surface
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IdolSorting(Component):
    source = (
        "Q8WY64, PMID 23419260 supports UBE2D and either K48 or K63 "
        "chains on LDLR. Resolve initiation and one extension as a "
        "minimal chain proxy, no claim of a measured sorting threshold. "
        "PMID 23382078 supports clathrin-independent entry. Assume "
        "unliganded surface receptor, 1 T per transfer at unit MYLIP "
        "and charged E2 as for KLHDC10, then 1 T to endosomal commitment."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    tag = cycle(rate=activity * enzyme * donor * receptor,
                per_cycle=[move(1, donor, spent), move(1, receptor, first)])
    extend = cycle(rate=activity * enzyme * donor * first,
                   per_cycle=[move(1, donor, spent), move(1, first, extended)], publish_extent=True)
    divert = flow(source=extended, target=committed, rate=entry * extended, publish_total=True)


active, first, extended, committed = (
    cell.stock(cytosol, name, U) for name in (
        "surface_active_mylip", "surface_ldlr_ub", "surface_ldlr_ub2", "endosomal_ldlr_ub2",
    )
)
parts: tuple[Component, ...] = (
    # Autoubiquitination in l09_mylip_auto draws on the same active enzyme
    # as the first-order loss below, which now stands for the other routes.
    Access(pool=active).named("l01_surface_active_mylip_access"),
    IdolSorting(enzyme=active, donor=charged, spent=e2, receptor=surface,
                first=first, extended=extended, committed=committed),
    synthesis(active, 0 * U / T, source="Optional membrane-recruited MYLIP pulse."),
    degradation(active, 0.1 / T, source="Assume effective lifetime ten transfer intervals."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, first, extended, committed)}
