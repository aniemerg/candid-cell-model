"""Q93050, PMIDs 33065002 and 33833240. Select a1-containing
neuronal V0, one a1 per sector. Count the anchor from ER capture
through c-ring assembly, Golgi passage and pump use. Only in an
a1-only neuronal cohort enable the extra vesicle destination. Vary
delivery at fixed spare V1 and follow existing VGLUT1 demand,
endosomal acidification and ATP use.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_vglut1 import pump
from runs.contributions.l09_atp6v0e1 import kit, golgi, v1, rave
from runs.contributions.l09_atp6v0c import RingAddition
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AOneLoading(RingAddition):
    source = (
        "Assume 1 T encounter at unit cytosol-facing ER partner. "
        "Use ordered a1 then e1 capture only as a bookkeeping choice."
    )


class VesicleDestination(Component):
    source = (
        "Assume access through endosomal sorting and transfer mRAVE "
        "assembly kinetics from the recycling pool, 0.5/T at unit V1 "
        "and catalyst. Set neuronal availability to one only for the "
        "synaptic pulse. Reuse established pump loss and exchange."
    )
    sector: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    neuronal = parameter(0, within=(0, 1))
    delivery = parameter(0.5 / (U * U * T), nonnegative=True)
    arrive = cycle(rate=neuronal * delivery * sector * head * factor,
                   per_cycle=[move(1, sector, pump), spend(1, head)], publish_extent=True)


a1 = cell.stock(cytosol, "er_atp6v0a1", U)
rest = cell.stock(cytosol, "er_v0_c_double_prime_without_a1_e1_or_c", U)
parts: tuple[Component, ...] = (
    AOneLoading(subunit=a1, before=rest, after=kit),
    Access(pool=a1).named("atp6v0a1_access"),
    synthesis(a1, 0 * U / T, source="Optional ER a1 pulse."),
    degradation(a1, 0.1 / T, source="Borrow 10 T unincorporated c lifetime."),
    VesicleDestination(sector=golgi, head=v1, factor=rave, pump=pump),
)
start: dict[Stock, Quantity] = {a1: 0 * U, rest: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_atp6v0a1 = measured_lifetime("ATP6V0A1", a1)
parts = life_atp6v0a1.renew(parts)
start.update(life_atp6v0a1.start)
