"""Developing neuronal pulse. Start with the existing soluble KLHL15
client. Compare DCX and MAP7D2 access with varying DCLK1. Include both
bound states in lattice balance and tail-marked states in phosphate
balance. Preserve the existing route to proteasomes for both free forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_mark1 import bare
from runs.contributions.l09_klhl15 import start as clients, active, donor, Tagging
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DclkTail(Component):
    source = (
        "O15075 PMID 34310279 purified DCLK1 autophosphorylation and "
        "microtubule binding. Model full-length tail self-limitation "
        "as one cis event with assumed 1 T time at 1 U ATP. Tail-marked "
        "protein remains binding competent. Omit DCX-domain hyperphosphorylation "
        "in this interval. Borrow DCX 1/(U T) docking and 2 T residence "
        "for both forms, limiting transfer to the mobile fraction."
    )
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U*T), nonnegative=True)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=transfer * free * atp, per_cycle=[move(1, free, marked), move(1, atp, adp)],
                 publish_extent=True)
    dock = cycle(rate=bind * free * track, per_cycle=[move(1, track, bound), spend(1, free)])
    leave = cycle(rate=off * bound, per_cycle=[move(1, bound, track), form(1, free)])
    attach = cycle(rate=bind * marked * track, per_cycle=[move(1, track, held), spend(1, marked)])
    detach = cycle(rate=off * held, per_cycle=[move(1, held, track), form(1, marked)])


free = next(s for s in clients if s.key == f"{cytosol.key}.eligible_dclk1")
tagged = next(s for s in clients if s.key == f"{cytosol.key}.tagged_dclk1")
marked, bound, held = (cell.stock(cytosol, name, U) for name in
                       ("tail_marked_dclk1", "lattice_dclk1", "lattice_tail_marked_dclk1"))
parts: tuple[Component, ...] = (
    Access(pool=free).named("eligible_dclk1_access"),
    Access(pool=marked).named("marked_dclk1_access"),
    DclkTail(free=free, marked=marked, track=bare, bound=bound, held=held, atp=atp_c, adp=adp_c),
    # Assume unchanged recognition, stop resolving phosphate upon tagging.
    Tagging(ligase=active, donor=donor, client=marked, tagged=tagged).named("tag_tail_marked_dclk1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (marked, bound, held)}
