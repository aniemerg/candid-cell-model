"""RABGAP1 occupancy competes with GARP for accessible Rab6A-GTP.

Compare TGN carrier capture and GALNT1 withdrawal at equal RIC1 input.
Count the complex with active Rab6A, GTP and RABGAP1. Intrinsic
hydrolysis remains on the free cohort in l07_rab6a.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l11_ric1 import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RabSixBinding(Component):
    source = (
        "R-HSA-8854303 PMID 10202141 PTB-mediated association. Restrict "
        "to binding given conflicting catalytic evidence including "
        "Fuchs LMU dissertation 8283 Fig 3.7 prenylated Rab6. Assume "
        "one RABGAP1 per mobile Rab6A patch excludes other effectors. "
        "Borrow GARP capture and 2 T residence with 2/T access. "
        "Hepatocyte 18100 copies/cell do not specify accessible fraction."
    )
    protein: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(protein, capacity=limit * protein, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * protein * rab,
                 per_cycle=[move(1, rab, bound), spend(1, protein)], publish_extent=True)
    unbind = cycle(rate=release * bound, per_cycle=[move(1, bound, rab), form(1, protein)])


free = cell.stock(cytosol, "available_rabgap1", U)
bound = cell.stock(cytosol, "rabgap1_rab6a_gtp", U)
parts: tuple[Component, ...] = (
    RabSixBinding(protein=free, rab=mobile, bound=bound),
    synthesis(free, 0 * U / T, source="Optional TGN-accessible pulse."),
    degradation(free, 0.1 / T, source="Borrow EPI64 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}


# RABGAP1 (UniProt Q9Y3P9, GO:0005096) supplies the cytosol pool read by RabSixBinding.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "RABGAP1", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
