"""Resolve endonucleolysis within the supplied surveillance cohort.

R-HSA-927830, Huntzinger et al. and Eberle et al. support SMG6 cleavage
and downstream XRN1 clearance. Model the SMG5/7-associated branch only,
without requiring a constitutive trimer. Interception competes with
POP2 handoff on the same bound substrate. Return one dimer and the
reader with dephosphorylation implicit. Keep the capped upstream fragment
for subsequent processing and count the downstream fragment separately
through digestion. One cut yields two ends, not two RNA equivalents.

Use a 1/T cleavage hazard at unit SMG6, half the POP2 hazard at unit
enzyme. Free water and divalent ions buffered. No ATP debit for hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_dcp2 as decay, l04_smg1 as nmd, l10_smg7 as branch
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NMDIncision(Component):
    source = "R-HSA-927830. Share three substrate pools per T as for SMG7 recruitment."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    upstream: Stock = reads_amount(U)
    downstream: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    incise = cycle(
        rate=activity * enzyme * substrate,
        per_cycle=[spend(1, substrate), form(1, dimer), form(1, reader),
                   form(1, upstream), form(1, downstream)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_smg6", U)
upstream = cell.stock(cytosol, "smg6_capped_fragment", U)
incision = NMDIncision(
    enzyme=active, substrate=branch.bound, dimer=branch.dimer, reader=nmd.upf1,
    upstream=upstream, downstream=decay.smg6_body,
)
parts: tuple[Component, ...] = (
    incision,
    synthesis(active, 0.1 * U / T, source="Effective cytosolic SMG6 supply."),
    degradation(active, 0.1 / T, source="Borrow POP2 replacement scale."),
)
start: dict[Stock, Quantity] = {active: 1 * U, upstream: 0 * U}
