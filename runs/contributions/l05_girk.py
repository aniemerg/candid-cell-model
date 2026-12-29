"""CPX-3278 (ECO:0005544) leaves both multiplicities unresolved.
Atrial cross-linking and densitometry (PMID 9478984) support an
average 2:2 GIRK1:GIRK4 tetramer. Use that single composition and
pair heterodimers. Assume 1 T steps at unit partner amounts. Model
opening as rapid encounters with accessible G beta gamma from Go,
with buffered PIP2 and negligible sequestration of the signal.

Assume a fixed potential above the potassium reversal potential,
so outward current is allowed despite inward rectification. At 1 U
open, return 10% of intracellular K per T to the bath, comparable
to pump demand. No voltage trajectory inferred. Supply chain pulses
explicitly. Two of each remain in all tetramers."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gnao1 import partner
from runs.contributions.l10_nak import potassium_in, potassium_out


class AtrialChannel(Component):
    source = __doc__
    girk1: Stock = reads_amount(U)
    girk4: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    assembly = parameter(0.5 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    activation = parameter(1 / (U * T), nonnegative=True)
    deactivation = parameter(1 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    pair = cycle(rate=pairing * girk1 * girk4,
                 per_cycle=[spend(1, girk1), spend(1, girk4), form(1, dimer)])
    assemble = cycle(rate=assembly * dimer * dimer,
                     per_cycle=[spend(2, dimer), form(1, tetramer)])
    deliver = flow(source=tetramer, target=closed, rate=transit * tetramer)
    activate = flow(source=closed, target=opened, rate=activation * signal * closed)
    deactivate = flow(source=opened, target=closed, rate=deactivation * opened)
    efflux = flow(source=inside, target=outside, rate=permeability * opened * inside,
                  publish_total=True)


girk1 = cell.stock(cytosol, "girk1", U)
girk4 = cell.stock(cytosol, "girk4", U)
dimer = cell.stock(cytosol, "girk1_girk4", U)
tetramer = cell.stock(cytosol, "ikach_in_transit", U)
closed = cell.stock(cytosol, "ikach_closed", U)
opened = cell.stock(cytosol, "ikach_open", U)
reaction = AtrialChannel(
    girk1=girk1,
    girk4=girk4,
    dimer=dimer,
    tetramer=tetramer,
    closed=closed,
    opened=opened,
    signal=partner,
    inside=potassium_in,
    outside=potassium_out,
)
# l01_girk24 pairs the same GIRK4 chains with GIRK2.
parts: tuple[Component, ...] = (reaction, Access(pool=girk4).named("girk4_chain_access"))
start: dict[Stock, Quantity] = {
    girk1: 0 * U,
    girk4: 0 * U,
    dimer: 0 * U,
    tetramer: 0 * U,
    closed: 0 * U,
    opened: 0 * U,
}
