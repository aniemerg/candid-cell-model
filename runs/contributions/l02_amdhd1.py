"""Partition cytosolic imidazolonepropionate before FTCD uses THF.

Q96NU7 row 623884 (IEA), RHEA:23660. UniProt Q96NU7 assigns human
imidazolonepropionase activity by similarity. PMC3429618 distinguishes
spontaneous ring cleavage yielding formylisoglutamine from the reaction
producing formiminoglutamate. Borrow the chemical distinction only.
Assume excess water. No further fate assigned to the side product.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs import expression_sources
from runs.contributions.l01_ftcd import figlu
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RingOpening(Component):
    source = (
        "Q96NU7 GO:0050480. Set the unit-enzyme hydrolysis hazard to "
        "the 1/T reference of l01_ftcd and assume slower spontaneous "
        "loss over 4 T. Share access beyond twice the reference hazard."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    diverted: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    decay = parameter(0.25 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)
    open_ring = flow(source=substrate, target=productive, rate=hydrolysis * active * substrate,
                     publish_total=True)
    side = flow(source=substrate, target=diverted, rate=decay * substrate, publish_total=True)


active = cell.stock(cytosol, "active_amdhd1", U)
substrate = cell.stock(cytosol, "imidazolonepropionate", U)
diverted = cell.stock(cytosol, "formylisoglutamine", U)
route = RingOpening(active=active, substrate=substrate, productive=figlu, diverted=diverted)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assumed steady delivery of active enzyme."),
    degradation(active, 0.05 / T, source="Borrow FTCD 20 T mean lifetime."),
)
# Pulse substrate and compare methenyl-THF at matched serine input across
# hydrolysis rates. Remaining + diverted + open_ring.total counts the pulse.
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U, diverted: 0 * U}


# AMDHD1 (UniProt Q96NU7, RHEA:23660) supplies the cytosol pool read by RingOpening.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "AMDHD1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
