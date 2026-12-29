"""An explicit ESCRT-I pulse competes with retromer and MGRN1.

At fixed eligible ubiquitinated cargo compare retrieval and VPS4A
commitment. Count one TSG101, VPS28, VPS37A and UBAP1 in each free
tetramer and occupied tetramer, plus one cargo only when occupied.
The resident, rapidly exchanging background stays in l11_vps25.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_mgrn1 import client
from runs.contributions.l11_vps25 import assembled, selected
from runs.contributions.l11_vps26b import eligible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalSelection(Component):
    source = (
        "Reactome R-HSA-917730 PMID 22405001 human ESCRT-I 1:1:1:1 "
        "and UBAP1 ubiquitin recognition. Select VPS37A and one accessible "
        "cargo patch per tetramer. Assume stable partner trio and rapid "
        "ESCRT-II reuse. Borrow ESCRT-II unit association and 0.25/T "
        "release, 1/T handoff at unit ESCRT-II and 2/T access. Total "
        "hepatocyte VPS28 counts do not resolve available partners."
    )
    tsg: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(tsg, capacity=limit * tsg, grant=proportional)
    sites = share(free, capacity=limit * free, grant=proportional)
    exits = share(occupied, capacity=limit * occupied, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    assemble = cycle(rate=binding * tsg * partners, per_cycle=[move(1, tsg, free), spend(1, partners)])
    dissociate = cycle(rate=release * free, per_cycle=[move(1, free, tsg), form(1, partners)])
    capture = cycle(rate=binding * free * cargo, per_cycle=[move(1, free, occupied), spend(1, cargo)])
    abort = cycle(rate=release * occupied, per_cycle=[move(1, occupied, free), form(1, cargo)])
    handoff = cycle(rate=binding * occupied * acceptor,
                    per_cycle=[move(1, occupied, free), form(1, product)], publish_extent=True)


partners, free, occupied = (
    cell.stock(cytosol, name, U) for name in (
        "ubap1_vps28_vps37a", "free_ubap1_escrt_i", "cargo_ubap1_escrt_i",
    )
)
parts: tuple[Component, ...] = (
    EndosomalSelection(tsg=client, partners=partners, free=free, cargo=eligible, occupied=occupied,
                       acceptor=assembled, product=selected),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (partners, free, occupied)}
