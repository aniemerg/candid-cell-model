"""Reversibly reserve cytosolic DVL3 before G3BP2 association.

UniProt Q6DKJ4, doi:10.1038/ncb1405 and PMID 20970343 support a
redox-sensitive NXN-Dvl reservoir. Resolve binding-competent NXN only.
RHEA:18749 does not identify DVL3 as substrate, so no NAD(H) flux or
DVL3 disulfide conversion. Oxidation state is a boundary condition.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l06_dvl3 import dvl3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class NxnReservoir(Component):
    source = (
        "Assume one DVL3 per binding site, inaccessible to WntScaffold "
        "while held. Borrow G3BP2 association at unit stocks and 2 T "
        "residence for a neutral competition comparison. Allow both "
        "unit demands per T. KLHL12 turnover is outside this pulse."
    )
    free: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(scaffold, capacity=limit * scaffold, grant=proportional)
    reserve = cycle(rate=capture * free * scaffold,
                    per_cycle=[move(1, scaffold, bound), spend(1, free)], publish_extent=True)
    return_dvl = cycle(rate=release * bound,
                       per_cycle=[move(1, bound, scaffold), form(1, free)])


active = cell.stock(cytosol, "dvl_binding_competent_nxn", U)
held = cell.stock(cytosol, "nxn_held_dvl3", U)
route = NxnReservoir(free=active, scaffold=dvl3, bound=held)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume unit steady free NXN in reducing context."),
    degradation(active, 0.05 / T, source="Free NXN lifetime assumed ten binding residences."),
    SharedDraw(pool=active).named("cytosol_dvl_binding_competent_nxn_shared_draw"),
)
# At equal DVL3, methylated G3BP2 and engaged receptor pulses, vary
# capture and compare WntScaffold.prime. DVL3 = free + held + paired
# + docked. Free plus held NXN changes by supply minus loss alone.
start: dict[Stock, Quantity] = {active: 1 * U, held: 0 * U}
