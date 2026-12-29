"""Q9BQE3 RHEA:19669, PMID 34996871. Borrow the adjacent
beta-GTP hydrolysis mechanism for a dilute TUBA1C dimer pulse on
l12_tuba1b ends. Alpha-bound GTP is retained. Assume shared end
compatibility, ignoring consecutive rare tracer additions. After
burial both isotypes enter the same KRIT1-accessible lattice.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_krit_tracks import sites
from runs.contributions.l12_tuba1b import tip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MixedInterface(Component):
    source = (
        "Borrow l12_tuba1b unit-end addition, reversal and hydrolysis "
        "hazards. Each event releases the older dimer into mature lattice "
        "and leaves the incoming species at the tip. Share unresolved "
        "interfaces at two equivalents per T. Water buffered."
    )
    old: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    new: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pair, capacity=limit * pair, grant=proportional)
    addition = parameter(0.5 / (U * T), nonnegative=True)
    reversal = parameter(0.25 / T, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    extend = cycle(rate=addition * old * incoming,
                   per_cycle=[move(1, old, pair), spend(1, incoming)])
    reverse = cycle(rate=reversal * pair, per_cycle=[move(1, pair, old), form(1, incoming)])
    bury = cycle(rate=activity * pair,
                 per_cycle=[move(1, pair, new), form(1, mature), form(1, pi)], publish_extent=True)


class EndAccess(Component):
    source = "Allow two terminal uses per T across unlabeled and tracer additions."
    end: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(end, capacity=limit * end, grant=proportional)


tracer, labeled, bc, cb = (
    cell.stock(cytosol, name, U) for name in (
        "tuba1c_gtp_dimer", "tuba1c_terminal", "tuba1b_then_1c", "tuba1c_then_1b",
    )
)
parts: tuple[Component, ...] = (
    EndAccess(end=tip),
    MixedInterface(old=tip, incoming=tracer, pair=bc, new=labeled,
                   mature=sites, pi=phosphate_c).named("add_tuba1c"),
    MixedInterface(old=labeled, incoming=soluble, pair=cb, new=tip,
                   mature=sites, pi=phosphate_c).named("bury_tuba1c"),
)
# Replace a small portion of soluble with tracer. One label in each
# mixed interface, plus tracer, labeled and cumulative burial from cb.
start: dict[Stock, Quantity] = {s: 0 * U for s in (tracer, labeled, bc, cb)}
