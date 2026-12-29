"""Replace matched BBS1/4/5/8/18 sets with separate inputs.

At fixed BBS2:7:9 core compare LZTFL1 occupancy and ciliary cargo
export across BBS5 abundances. Only fully assembled coats enter the
existing gate. Count core in both intermediates and completed coats,
BBS5 in the later intermediate and coats, BBS4 only in coats after
incorporation. Do not also supply the same material as matched sets.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_bbsome import core, assembled
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BbsFiveDock(SkaPairing):
    source = (
        "Q8N3I7 PMC3370246 core formation and late BBS4. Choose one "
        "permitted order for BBS5 relative to BBS1/8. Reversible "
        "association 1/(U T), escape 0.5/T until closure assumed."
    )


class BbsAddition(Component):
    source = (
        "PMID 22500027 and PMID 24026985. Group BBS1/8/18 as matched "
        "inputs without assuming a soluble trimer. Transfer the original "
        "irreversible 1/(U T) assembly scale to both additions."
    )
    precursor: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    rate = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=rate * precursor * incoming,
                 per_cycle=[move(1, precursor, product), spend(1, incoming)], publish_extent=True)


sets, five, four, partial, open_coat = states = tuple(cell.stock(cytosol, name, U) for name in
    ("bbs1_8_18_sets", "free_bbs5", "free_bbs4", "bbsome_minus_4_5", "bbsome_minus_4"))
parts: tuple[Component, ...] = (
    Access(pool=core).named("bbs279_access"),
    Access(pool=open_coat).named("bbs5_open_access"),
    BbsAddition(precursor=core, incoming=sets, product=partial).named("bbs_core_expansion"),
    BbsFiveDock(first=partial, second=five, pair=open_coat),
    BbsAddition(precursor=open_coat, incoming=four, product=assembled).named("bbs4_closure"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
