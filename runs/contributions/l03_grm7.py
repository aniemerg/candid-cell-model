"""Q14831 426017-18, 426026-29. doi:10.1038/s41467-019-13407-8
supports a low-sensitivity mGluR7 homodimer distinct from mGluR2/7.
Pool the sites into one effective occupancy per receptor. Assume a Gi2
and Gi-sensitive cyclase context. Rapid Gi encounters shift cyclase
to a temporarily unavailable state with negligible sequestration of
Gi2. This small-effector approximation retains existing GTP hydrolysis.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_adrb1 import cyclase
from runs.contributions.l08_gnai2 import resting, active
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_eaat2 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PresynapticGiResponse(Component):
    source = (
        "Q14831. Assume tenfold higher effective ligand midpoint than "
        "GRM1 for sensitivity comparison. Borrow HCAR1 Gi exchange scale. "
        "Assume cyclase recovery over 1 T with equal entry at unit active "
        "Gi2. Share both cyclase states with retirement at up to 2/T."
    )
    free: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    binding = parameter(0.1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    inhibition = parameter(1 / (U * T), nonnegative=True)
    recovery = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)
    reserve = share(blocked, capacity=limit * blocked, grant=proportional)
    bind = cycle(rate=binding * free * ligand,
                 per_cycle=[spend(1, free), spend(1, ligand), form(1, occupied)])
    detach = cycle(rate=dissociation * occupied,
                   per_cycle=[spend(1, occupied), form(1, free), form(1, ligand)])
    activate = cycle(rate=exchange * occupied * ready * donor,
                     per_cycle=[move(1, ready, signal), move(1, donor, released)], publish_extent=True)
    suppress = flow(source=available, target=blocked, rate=inhibition * available * signal)
    restore = flow(source=blocked, target=available, rate=recovery * blocked)


free = cell.stock(cytosol, "surface_grm7_dimers", U)
bound = cell.stock(cytosol, "glutamate_grm7", U)
inhibited = cell.stock(cytosol, "gi_inhibited_cyclase", U)
response = PresynapticGiResponse(free=free, ligand=outside, occupied=bound, ready=resting,
                                 signal=active, donor=gtp, released=gdp, available=cyclase, blocked=inhibited)
loss = degradation(inhibited, 0.1 / T, source="Match existing cyclase degradation in the inhibited state.")
parts: tuple[Component, ...] = (response, loss)
# Optional stable receptor cohort. Other Gi2 inputs can inhibit cyclase independently.
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U, inhibited: 0 * U}
