"""Resolve the C4 mark before the G6 visit of an extra glycine tRNA
cohort. Vary TRMT13 versus THUMPD3 separately. Each mark releases
one SAH. Both ribose states reach THUMPD3 and then GARS1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs import expression_sources
from runs.contributions.l06_thumpd3 import precursor
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RiboseMethylation(Component):
    source = (
        "Reactome 99 R-HSA-6788684 and UniProt Q5VVL2 (automatic "
        "substrate assignment). DOI 10.15252/embj.2021108544 supports "
        "human cytosolic glycine tRNA recognition. Assume eligible "
        "C4 and G6 on this pulse and this order only for bookkeeping. "
        "Use rapid nucleocytosolic exchange and 1/T transfer at 4 U "
        "SAM and unit enzyme, 1 T transit, 2/T combined access. No "
        "requirement for prior C4 marking in subsequent G6 processing."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    exits = share(substrate, capacity=ceiling * substrate, grant=proportional)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    modify = cycle(rate=activity * enzyme * substrate * donor,
                   per_cycle=[move(1, substrate, marked), move(1, donor, spent)], publish_extent=True)
    plain = flow(source=substrate, target=delivered, rate=transit * substrate, publish_total=True)
    modified = flow(source=marked, target=delivered, rate=transit * marked, publish_total=True)


active = cell.stock(cytosol, "active_trmt13", U)
unmarked = cell.stock(cytosol, "trna_gly_c4", U)
marked = cell.stock(cytosol, "trna_gly_cm4", U)
route = RiboseMethylation(enzyme=active, substrate=unmarked, marked=marked,
                         delivered=precursor, donor=sam, spent=sah)
supply = synthesis(active, 0.1 * U / T, source="Assume balanced active supply at 1 U.")
loss = degradation(active, 0.1 / T, source="Borrow THUMPD3 lifetime 10 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, unmarked: 0 * U, marked: 0 * U}


# TRMT13 (UniProt Q9NUP7, RHEA:32767) supplies the cytosol pool read by RiboseMethylation.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "TRMT13", active, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
