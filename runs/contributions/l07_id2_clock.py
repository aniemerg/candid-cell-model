"""Q02363. PMC2998095 reports ID2 interactions with CLOCK and
BMAL1 and altered localization with reduced mouse Per1 response.
Model reversible cytosolic retention before dimer assembly. Assume
compatibility with primed forms without inferring site selectivity.
Use the bHLH inhibitor in l12_zbtb18. Neither the FANCD2 complex
nor ciliary polycystin channel function is implicated here.

Compare enabled ID2 export with the nuclear-only pulse. Each
sequestered protein excludes ID2 from HEB binding and cannot enter
the shared CLOCK:BMAL1 delivery route. Follow PER1 message and
HEB availability separately. Count one ID2 per captured chain,
one phosphate on retained BMAL1 and two on retained CLOCK. Use
existing nuclear ID2 production and loss, protect cytosolic chains
over the brief transit comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l07_clock_import import competent, phospho
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_zbtb18 import inhibitor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IdTransit(Component):
    source = "Optional export at 0.5/T and 1/T return as for BMAL1. Transport machinery buffered."
    nuclear: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    outward = parameter(0 / T, nonnegative=True)
    inward = parameter(1 / T, nonnegative=True)
    leave = flow(source=nuclear, target=available, rate=outward * nuclear)
    enter = flow(source=available, target=nuclear, rate=inward * available)


class IdRetention(NucleosomeContact):
    source = "Match E-protein capture at 1/(U T) and 2 T residence for both clock partners."


free, held_clock, held_bmal1 = (
    cell.stock(cytosol, key, U) for key in ("cytosolic_id2", "id2_primed_clock", "id2_s90_bmal1")
)
parts: tuple[Component, ...] = (
    IdTransit(nuclear=inhibitor, available=free),
    RemodelerAccess(pool=free).named("id2_cytosolic_access"),
    RemodelerAccess(pool=competent).named("clock_primed_access"),
    IdRetention(reader=free, free=competent, bound=held_clock).named("id2_clock_capture"),
    IdRetention(reader=free, free=phospho, bound=held_bmal1).named("id2_bmal1_capture"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, held_clock, held_bmal1)}
