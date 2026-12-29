"""PMC8236919 and PMID 33185668. Resting cilia use PTCH1-linked
WWP1 and K63 ubiquitin for SMO exit. Supply unmodified inactive
receptor instead of pretagged l11_bbs1 cargo. Vary SHH at matched
WWP1 and follow SSTR3 competition for the BBS5-containing coat.
The activated SMO pool is separate. No free BBS5 capture assumed.

Each stage retains one SMO and one WWP1. Stage i holds i Ub and
each thioester intermediate one more. Return one UBE2L3 per transfer.
Assume three Ub in the exported package to match the internal
receptor convention. Chain length is illustrative.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_ube2l3 import charged, idle
from runs.contributions.l09_wwp1 import active
from runs.contributions.l11_bbs1 import cargo
from runs.contributions.l12_hhip import receptor
from runs.nuclear_inventory import cell


class RestingSmoRecognition(Component):
    source = (
        "Use unliganded PTCH1 as a nondepleting recruitment cue "
        "with 1 U half-response, representing the ciliary fraction "
        "in a resting receiving cell. Assume commitment on contact, "
        "1 T unit encounter at saturation and 1 T final release."
    )
    cue: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    initial: Stock = reads_amount(U)
    final: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=bind * ligase * substrate * cue / (1 * U + cue),
                    per_cycle=[move(1, substrate, initial), spend(1, ligase)])
    finish = cycle(rate=release * final,
                   per_cycle=[move(1, final, tagged), form(1, ligase)], publish_extent=True)


class CiliaryHectTransfer(Component):
    source = (
        "Assume rapid ciliary access of charged E2 and reuse UBE2L3 "
        "for each transfer. Match l09_wwp1 1/(U T) thioester loading "
        "and 1/T discharge to the client or growing K63 chain."
    )
    before: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    load = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    relay = cycle(rate=load * before * donor,
                  per_cycle=[move(1, before, loaded), move(1, donor, released)])
    extend = cycle(rate=transfer * loaded, per_cycle=[move(1, loaded, after)])


resting = cell.stock(cilium, "unmodified_inactive_smo", U)
stages = tuple(cell.stock(cilium, f"wwp1_smo_ub_{i}", U) for i in range(4))
loaded = tuple(cell.stock(cilium, f"ub_wwp1_smo_ub_{i}", U) for i in range(3))
parts: tuple[Component, ...] = (
    RestingSmoRecognition(cue=receptor, ligase=active, substrate=resting,
                          initial=stages[0], final=stages[-1], tagged=cargo),
    *(CiliaryHectTransfer(before=stages[i], donor=charged, released=idle,
                          loaded=loaded[i], after=stages[i+1]).named(f"smo_k63_transfer_{i}")
      for i in range(3)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (resting, *stages, *loaded)}
