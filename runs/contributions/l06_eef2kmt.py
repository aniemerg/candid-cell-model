"""Interpret initial l06_eef2 active factor as unmarked for this pulse.
Compare SAM demand with or without EEF2KMT while retaining both forms
as competent translocases. Count eEF2 across both free and occupied pairs.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs import expression_sources
from runs.contributions import l06_eef2 as e, l06_queuine as q, translation as tr
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FactorMethylation(Component):
    source = (
        "Q96G04 RHEA:54192, PMID 25231979: FAM86A trimethylates human "
        "eEF2 Lys525. Pool three SAM transfers on free factor and use "
        "rapid nucleocytosolic donor exchange. Assume one limiting donor "
        "encounter, 1/T conversion at unit catalyst and 4 U SAM. Assign "
        "equal translation kinetics to both forms, leaving any effect on "
        "fidelity unresolved. Share the same 6/T access scale as l06_eef2."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    ceiling = parameter(6 / T, nonnegative=True)
    access = share(ready, capacity=ceiling * ready, grant=proportional)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    methylate = cycle(rate=activity * enzyme * substrate * donor,
                      per_cycle=[move(1, substrate, modified), move(3, donor, spent)], publish_extent=True)


active = cell.stock(cytosol, "active_eef2kmt", U)
modified = cell.stock(cytosol, "eef2_trimethyl", U)
bound = cell.stock(cytosol, "eef2_trimethyl_bound_80s", U)
transfer = FactorMethylation(enzyme=active, substrate=e.active, modified=modified,
                             donor=sam, spent=sah, ready=q.ready)
step = e.Translocation(active=modified, ready=q.ready, bound=bound, free=tr.free,
                       product=q.product).named("trimethyl_eef2_translocation")
supply = synthesis(active, 0 * U / T, source="Optional cytosolic enzyme cohort.")
loss = degradation(active, 0.05 / T, source="Assume enzyme lifetime 20 T.")
retire = degradation(modified, 0.05 / T, source="Match free unmarked eEF2 loss.")
parts: tuple[Component, ...] = (transfer, step, supply, loss, retire)
start: dict[Stock, Quantity] = {active: 0 * U, modified: 0 * U, bound: 0 * U}


# EEF2KMT (UniProt Q96G04, RHEA:54192) supplies the cytosol pool read by FactorMethylation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "EEF2KMT", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
