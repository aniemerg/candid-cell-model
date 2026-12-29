"""Calcium-sensitive capture by an accessible ciliary enkurin cohort.

Q8TC29, PMID 15385169 reports calcium-dependent calmodulin binding
in mouse enkurin. Extrapolate to an accessible human adapter fraction
only. Exclude buried doublet sites and any channel gating inference.
Compare l02_akap5 calcineurin release under the same calcium pulse
with varied adapter and repaired CaM. Count bound once toward ENKUR
and CaM and four times toward total calcium.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l02_msra import repaired
from runs.contributions.l08_dynein2 import cilium
from runs.nuclear_inventory import cell


class EnkurinCapture(Component):
    source = (
        "Assume fast exchange with cytosol near the ciliary base. "
        "Borrow AKAP5 lumped four-calcium loading and linear calcium "
        "dependence, 1 T encounter at unit inputs and 1 T residence. "
        "Ignore intermediate occupancy and protein turnover in this pulse."
    )
    adapter: Stock = reads_amount(U)
    cam: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=capture * adapter * cam * ca,
                   per_cycle=[move(1, adapter, bound), spend(1, cam), spend(4, ca)])
    release = cycle(rate=off * bound,
                    per_cycle=[move(1, bound, adapter), form(1, cam), form(4, ca)])


adapter = cell.stock(cilium, "accessible_enkur", U)
bound = cell.stock(cilium, "enkur_cam_ca4", U)
parts: tuple[Component, ...] = (EnkurinCapture(adapter=adapter, cam=repaired, ca=calcium, bound=bound),)
start: dict[Stock, Quantity] = {adapter: 0 * U, bound: 0 * U}
