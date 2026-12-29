"""Human-GEM MAR04994. PMID 23458604, mammalian OCT1 in
oocytes, apparent spermidine K0.5 ~1 mM. Borrow as a scale
for human OCT1, at 1 µM/U outside and 1 mM/U inside as in
l08_slc22a16. The external midpoint therefore differs from hCT2.

At matched external spermidine and SRM input, compare SMS supply
as the imposed inward bias changes. The bath plus cytosol balance
includes both opposing transfers and downstream consumption.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_slc22a16 import bath, spermidine
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OctOne(Component):
    source = (
        "Assume electrogenic transport of free trivalent spermidine. "
        "Assign all voltage bias to return, exp(3 F V/RT) about 0.011 "
        "at imposed -40 mV and 310 K. Use 1 at zero voltage. Assume "
        "symmetric binding, no competing cations and hCT2 1/T maximum."
    )
    active: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    bias = parameter(0.011, nonnegative=True)
    maximum = parameter(1 / T, nonnegative=True)
    _out = external / (1000 * U)
    _in = internal / (1 * U)
    _scale = maximum * active / (1 + _out + _in)
    uptake = flow(source=external, target=internal, rate=_scale * _out, publish_total=True)
    release = flow(source=internal, target=external, rate=_scale * _in * bias, publish_total=True)


carrier = cell.stock(cytosol, "surface_slc22a1", U)
route = OctOne(active=carrier, external=bath, internal=spermidine)
parts: tuple[Component, ...] = (
    route, Access(pool=bath).named("external_spermidine_access"),
    synthesis(carrier, 0 * U / T, source="Optional hepatic surface pulse."),
    degradation(carrier, 0.1 / T, source="Borrow hCT2 10 T illustrative residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
