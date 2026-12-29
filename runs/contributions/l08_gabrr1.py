"""P24046 RHEA:29823. PMID 8920250 human rho1 coexpression
in oocytes supports five equivalent sites and a three-site opening
threshold. Model rapid opening upon reaching threshold and keep
additional sites accessible. No desensitization in the short pulse.

Compare GABA available to rho3 and KCC2 chloride recovery. Count
five chains per assembled receptor and j ligands per state j,
including both nonconducting partially occupied states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l05_gabaa as g, l11_copii as coat
from runs.contributions.l09_gabrr3 import Homomer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


def binding_step(j: int, cohort: tuple[Stock, ...], label: str) -> Component:
    class Occupancy(Component):
        source = (
            "Independent sites. Weight association by vacancies and "
            "release by bound sites. Assume 1 U per-site Kd and 2 T "
            "residence as in the illustrative rho3 time scale."
        )
        before: Stock = reads_amount(U)
        after: Stock = reads_amount(U)
        ligand: Stock = reads_amount(U)
        association = parameter((5 - j) * 0.5 / (U * T), nonnegative=True)
        release = parameter((j + 1) * 0.5 / T, nonnegative=True)
        bind = cycle(rate=association * before * ligand,
                     per_cycle=[move(1, before, after), spend(1, ligand)])
        unbind = cycle(rate=release * after,
                       per_cycle=[move(1, after, before), form(1, ligand)])

    return Occupancy(before=cohort[j], after=cohort[j + 1], ligand=g.outside).named(f"{label}_step_{j}")


class RhoOnePassage(Component):
    source = "Borrow rho3 symmetric zero-voltage permeability with equal conductance above threshold."
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    permeability = parameter(1 / (U * T), nonnegative=True)
    _rate = permeability * (three + four + five)
    inward = flow(source=co, target=ci, rate=_rate * co, publish_total=True)
    outward = flow(source=ci, target=co, rate=_rate * ci, publish_total=True)


chain, ring, loaded, outbound, golgi = (
    cell.stock(cytosol, "gabrr1_" + s, U) for s in ("chain", "er", "loaded", "outbound", "golgi")
)
states = tuple(cell.stock(cytosol, f"rho1_bound_{j}", U) for j in range(6))
parts: tuple[Component, ...] = (
    Homomer(subunit=chain, ring=ring).named("rho1_ring"),
    coat.Budding(cargo=ring, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("rho1_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=states[0]).named("rho1_delivery"),
    *(binding_step(j, states, "rho1") for j in range(5)),
    *(Access(pool=states[j]).named(f"rho1_access_{j}") for j in range(1, 5)),
    RhoOnePassage(three=states[3], four=states[4], five=states[5], ci=g.chloride_in, co=g.chloride_out),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (chain, ring, loaded, outbound, golgi, *states)}
