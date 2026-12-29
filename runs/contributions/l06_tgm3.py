"""Optional differentiating epidermis. At matched processed TGM3 and
calcium inputs follow SPRR2D attachment as soluble loricrin increases.
Each initial intrachain link costs one Gln/Lys pair in one molecule.
Do not consume the envelope acceptor or infer envelope incorporation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_sprr2d import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LoricrinLink(Component):
    source = (
        "Q08188 RHEA:54816, PMID 7592852 recombinant human loricrin "
        "in vitro favors intrachain linkage with TGM3. Borrow 1 T "
        "unit capture from l09_sprr2d calcium binding. Assume 1/T "
        "escape and 1/T turnover with protons buffered, retaining "
        "calcium while occupied. Resolve only the first link."
    )
    enzyme: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ammonia: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=bind * enzyme * client, per_cycle=[move(1, enzyme, bound), spend(1, client)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, enzyme), form(1, client)])
    link = cycle(rate=turnover * bound,
                 per_cycle=[move(1, bound, enzyme), form(1, product), form(1, ammonia)], publish_extent=True)


client, bound, linked = (cell.stock(cytosol, name, U) for name in
                         ("soluble_loricrin", "ca_tgm3_loricrin", "intrachain_linked_loricrin"))
parts: tuple[Component, ...] = (
    Access(pool=active).named("ca_tgm3_access"),
    Access(pool=bound).named("ca_tgm3_loricrin_access"),
    LoricrinLink(enzyme=active, client=client, bound=bound, product=linked, ammonia=ammonium),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (client, bound, linked)}
