"""Q70CQ3, PMC7362391. Human ubiquitylome work motivates
TOM-associated basal ubiquitin as a candidate nucleation site.
Choose a single accessible unphosphorylated attachment in the
l03_pink1_ub seed cohort. Ignore cleavage after Ser65 marking
as a limiting case, without assuming absolute resistance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_rhot1 import editor, ubiquitin
from runs.contributions.l03_pink1_ub import seed
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OuterSeedRemoval(Component):
    source = (
        "Borrow RHOT1 unit cleavage slope in the dilute regime. "
        "Buffer water. Each patch is an attachment site, independent "
        "of pore number. Do not infer restored TOM transport."
    )
    enzyme: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    remove = cycle(rate=cleavage * enzyme * tagged,
                   per_cycle=[move(1, tagged, bare), form(1, recycled)], publish_extent=True)


bare = cell.stock(cytosol, "outer_patch_after_usp30", U)
parts: tuple[Component, ...] = (
    OuterSeedRemoval(enzyme=editor, tagged=seed, bare=bare, recycled=ubiquitin),
    Access(pool=seed).named("pink1_usp30_seed_access"),
)
# At fixed stalled arrays compare released phospho-Parkin as USP30
# varies. One free ubiquitin per bare patch, none on the patch.
start: dict[Stock, Quantity] = {bare: 0 * U}
