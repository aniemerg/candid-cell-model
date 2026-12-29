"""Q86XR8. PMID 12717444 supports association of internalized
18 kDa FGF2 with translokin and subsequent nuclear localization.
PMID 19804566 distinguishes this route from secretion. Resolve the
inward cohort only. Assume rapid receptor capture and return of the
surface heparan chain after ligand handoff. Internalization precedes
cytosolic CEP57 binding. Sink denotes nuclear association without a
specific transport channel or transcriptional response.

Vary surface HPSE at fixed uptake and compare nuclear accumulation.
Count one FGF2 in each internal state plus free, retained and shed
forms in l05_hpse. Free and occupied CEP57 sum to the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_hpse import retained, original
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class TranslokinCapture(Component):
    source = __doc__
    surface: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    # Optional permissive receptor context, e.g. 0.5/T entry matching
    # ligand dissociation. Assume 1 T capture and arrival with 2 T
    # escape time. Do not expose shed-bound material to uptake.
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(surface, capacity=ceiling * surface, grant=proportional)
    exits = share(held, capacity=ceiling * held, grant=proportional)
    uptake = parameter(0 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    enter = cycle(rate=uptake * surface,
                  per_cycle=[move(1, surface, internal), form(1, chain)], publish_extent=True)
    bind = cycle(rate=binding * free * internal, per_cycle=[move(1, internal, held), spend(1, free)])
    escape = cycle(rate=off * held, per_cycle=[move(1, held, internal), form(1, free)])
    deliver = cycle(rate=delivery * held, per_cycle=[move(1, held, nuclear), form(1, free)], publish_extent=True)


internal = cell.stock(cytosol, "internalized_fgf2_18k", U)
free = cell.stock(cytosol, "available_translokin", U)
held = cell.stock(cytosol, "translokin_fgf2_18k", U)
nuclear = cell.stock(nucleus, "associated_fgf2_18k", U)
route = TranslokinCapture(surface=retained, chain=original, internal=internal, free=free, held=held, nuclear=nuclear)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (internal, free, held, nuclear)}
