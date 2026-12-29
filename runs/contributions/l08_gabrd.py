"""O14764 PMID 35355020, recombinant human extrasynaptic
receptors, cryo-EM and gating. Select the triheteromer with
one alpha4, three beta3 and one delta, with one beta3+/alpha4-
GABA pocket. Exclude histamine and the separate binary population.

At matched beta3 and GABA pulses compare CPX-2167 assembly and
KCC2 chloride recovery. Count one GABA per open delta pentamer
and two per open CPX-2167. Each state from ER assembly onward
retains all five chains during this short folded-subunit pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l05_gabaa as gaba, l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DeltaReceptor(Component):
    source = (
        "Assume effective assembly linear in available beta triplets "
        "and mass action in alpha and delta. Set 1 T assembly at one "
        "complete set. Borrow CPX-2167 unit ligand opening, closing "
        "and symmetric chloride passage. Assume binding opens directly."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    delta: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    assembly = parameter(1 / (3 * U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    permeability = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=assembly * alpha * beta * delta,
                     per_cycle=[spend(1, alpha), spend(3, beta), spend(1, delta), form(1, ring)],
                     publish_extent=True)
    bind = cycle(rate=binding * closed * ligand,
                 per_cycle=[move(1, closed, opened), spend(1, ligand)])
    unbind = cycle(rate=release * opened,
                   per_cycle=[move(1, opened, closed), form(1, ligand)])
    enter = flow(source=co, target=ci, rate=permeability * opened * co, publish_total=True)
    leave = flow(source=ci, target=co, rate=permeability * opened * ci, publish_total=True)


alpha = cell.stock(cytosol, "er_gabra4", U)
delta = cell.stock(cytosol, "er_gabrd", U)
ring, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "gaba_4333d_" + name, U)
    for name in ("er", "loaded", "outbound", "golgi", "closed", "open")
)
route = DeltaReceptor(alpha=alpha, beta=gaba.beta3, delta=delta, ring=ring,
                      ligand=gaba.outside, closed=closed, opened=opened,
                      ci=gaba.chloride_in, co=gaba.chloride_out)
parts: tuple[Component, ...] = (
    route,
    coat.Budding(cargo=ring, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("gabrd_budding"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("gabrd_delivery"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (alpha, delta, ring, loaded, outbound, golgi, closed, opened)
}
