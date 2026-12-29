"""Compare Rag-GTP after equal leucine and different cytosolic arginine pulses.

Include any new GATOR2 assembly and conserve CASTOR1 dimers in this
experiment. Assume rapid ligand equilibration and negligible depletion of
the shared arginine pool by sensor sites. Bound dimers release before
rebinding ligand. No CASTOR2 in this illustrative cohort.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, move,
    parameter, reads_amount, reads_flow, spend,
)
from runs.contributions.l06_arg1 import arginine
from runs.contributions.l06_gator import switch
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CastorCapture(Component):
    source = (
        "Q8WTX7 row 572763 and PMID 26972053, CASTOR1 binds arginine "
        "(Kd about 30 µM) and dissociates from GATOR2. Assume one effective "
        "site per homodimer, 100 µM/U as for leucine, and one dimer per "
        "available GATOR2 unit. Synthetic reversible docking on Rag timescale."
    )
    arg: Stock = reads_amount(U)
    sensor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    reload_flux: Flow = reads_flow(U / T)
    kd = parameter(0.3 * U, within=(0.001, 1000))
    docking = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.4 / T, nonnegative=True)
    capture = cycle(
        rate=docking * sensor * free * kd / (kd + arg),
        per_cycle=[spend(1, sensor), move(1, free, bound)],
    )
    detach = cycle(
        rate=release * bound,
        per_cycle=[form(1, sensor), move(1, bound, free)],
    )
    # Phenomenological reduction in net Rag activation per captured unit.
    # Leucine and KICSTOR still govern the opposite flux. This does not
    # assign nucleotide exchange activity to GATOR2.
    gate = control(target=reload_flux, replace=reload_flux.baseline * free / (1 * U))


sensor = cell.stock(cytosol, "uncomplexed_castor1_dimers", U)
free = cell.stock(cytosol, "castor_free_gator2", U)
bound = cell.stock(cytosol, "castor1_gator2", U)
binding = CastorCapture(arg=arginine, sensor=sensor, free=free, bound=bound,
                        reload_flux=switch.reload)
parts: tuple[Component, ...] = (
    binding,
    # Free GATOR2 is now also captured by the leucine sensor of
    # l06b_sesn_gator2, R-HSA-9639287, so the two sensors contend for this
    # pool. A pool two components spend needs one shared ceiling, declared
    # with the stock. No import of that module is added here.
    Access(pool=free).named("castor_free_gator2_access"),
)
start: dict[Stock, Quantity] = {sensor: 1 * U, free: 1 * U, bound: 0 * U}
