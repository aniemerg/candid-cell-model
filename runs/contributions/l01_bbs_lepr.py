"""PMID 19150989 and PMC4771807, mouse and cellular studies
of LepRb surface presentation. Resolve a post-Golgi LEPRb pulse
in a receptive neuronal cell. BBS1 recognition is assigned to an
intact BBS2-containing coat. Compare surface leptin capture and
NPHP5-dependent coat entry at fixed receptor and varying BBS2.
Each sorting carrier retains one coat and one receptor. Each
tether retains a receptor and exocyst until SNARE-dependent fusion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_bbsome import assembled
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions import l11_exocyst as ex
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LeprSorting(Component):
    source = (
        "Assume commitment of one mature chain per carrier in a "
        "BBSome-dependent subset. Pool sorting and outward transport "
        "into one 1 T unit encounter. Assume release at exocyst "
        "handoff with l11_exocyst rates and one SNARE set per fusion."
    )
    golgi: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    sort = parameter(1 / (U * T), nonnegative=True)
    export = cycle(rate=sort * coat * golgi,
                   per_cycle=[move(1, golgi, carrier), spend(1, coat)])
    handoff = cycle(rate=ex.delivery.capture * tether * carrier,
                    per_cycle=[move(1, carrier, docked), spend(1, tether), form(1, coat)])
    fuse = cycle(rate=ex.delivery.pairing * docked * ready,
                 per_cycle=[move(1, docked, surface), form(1, tether), move(1, ready, cis)],
                 publish_extent=True)


class LeptinEncounter(SkaPairing):
    source = (
        "Resolve only initial extracellular leptin capture by "
        "one available LEPRb chain. Assume 1/(U T) association and "
        "2 T residence. Stop before receptor oligomer signaling."
    )


golgi, carrier, docked, surface, leptin, occupied = states = tuple(cell.stock(cytosol, name, U) for name in (
    "golgi_leprb", "bbsome_leprb", "exocyst_leprb", "surface_leprb", "external_leptin", "leptin_leprb",
))
parts: tuple[Component, ...] = (
    LeprSorting(golgi=golgi, coat=assembled, carrier=carrier, tether=ex.free, docked=docked,
                ready=ex.ready, cis=ex.cis, surface=surface),
    LeptinEncounter(first=surface, second=leptin, pair=occupied),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
