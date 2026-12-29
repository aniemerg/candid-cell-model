"""Q15057. PMID 22344257 identifies ACAP2 as a Rab35 effector
and Arf6 GAP during neurite extension. Borrow that relationship for
a neuronal pulse. Separate internal and surface ARF6-GTP. Assume
reversible membrane transit and rapid mobilization after hydrolysis.
No new nucleotide exchange or specific cargo assigned here.

At fixed nonzero transit vary ACAP2. Compare NHE5 delivery and the
shared Rab35 recycling branch. Each complex holds one GTP-Rab35.
Sum internal with surface, other bound ARF6 and mobile ARF6-GDP.
Hydrolysis releases one phosphate, retaining both partners and GDP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_arap2 import active, mobile
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_tbc1d10b import active as rab35
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndosomalGap(Component):
    source = __doc__
    free: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Borrow ARAP2 membrane capture and turnover. Optional entry
    # hazard (e.g. 0.5/T) and 2 T return assume rapid vesicle transit.
    limit = parameter(2 / T, nonnegative=True)
    enzymes = share(free, capacity=limit * free, grant=proportional)
    exits = share(internal, capacity=limit * internal, grant=proportional)
    entry = parameter(0 / T, nonnegative=True)
    recycling = parameter(0.5 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    arrive = flow(source=surface, target=internal, rate=entry * surface)
    return_active = flow(source=internal, target=surface, rate=recycling * internal)
    recruit = cycle(rate=association * rab * free, per_cycle=[move(1, free, local), spend(1, rab)])
    leave = cycle(rate=release * local, per_cycle=[move(1, local, free), form(1, rab)])
    reset = cycle(rate=activity * local * internal, per_cycle=[move(1, internal, mobile), form(1, pi)],
                  publish_extent=True)


free = cell.stock(cytosol, "available_acap2", U)
local = cell.stock(cytosol, "rab35_gtp_acap2", U)
internal = cell.stock(cytosol, "endosomal_arf6_gtp", U)
route = EndosomalGap(free=free, rab=rab35, local=local, surface=active, internal=internal, mobile=mobile, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(free, 0 * U / T, source="Optional neuronal cohort."),
    degradation(free, 0.1 / T, source="Match ARAP2 free lifetime and protection while associated."),
)
start: dict[Stock, Quantity] = {free: 0 * U, local: 0 * U, internal: 0 * U}
