"""Complete the RPP14-POP5 center before both RPP30 additions.

Q969H6 and PMID 30454648, human RNase P. PMC9606464 describes
the two RPP30 copies flanking the center. Model just the P-directed
pulse, preloaded with RPP38. Compare RPP30 uptake, active
RNase P and leader removal across POP5 supplies at equal P3 and RPP40.
Count one POP5 in each downstream core and active particle. Assume
stable incorporation and illustrative assembly order. The separate
RPP38-limited cohort arrives with this center and both RPP30s.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l04_rpp40 import SubunitAccess
from runs.contributions.l06_rpp30 import core
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Pop5Center(Component):
    source = "Borrow RPP30 association timescale of 1 T at 1 U free subunit."
    protein: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=binding * protein * partial,
                 per_cycle=[move(1, partial, complete), spend(1, protein)], publish_extent=True)


free = cell.stock(nucleus, "free_pop5", U)
partial = cell.stock(nucleus, "rnase_p_before_pop5_rpp30_p3_rpp40", U)
# O95059, PMID 30454648. Assume one RPP14 preceding one POP5.
# Compare equal RNA sets supplied as empty versus partial with limiting
# free RPP14. Count RPP14 from partial through active RNase P and follow
# both RPP30 incorporation events and downstream leader cleavage.
rpp14 = cell.stock(nucleus, "free_rpp14", U)
empty = cell.stock(nucleus, "rnase_p_before_rpp14_pop5_rpp30_p3_rpp40", U)
parts: tuple[Component, ...] = (
    Pop5Center(protein=rpp14, partial=empty, complete=partial).named("rpp14_loading"),
    SubunitAccess(free=rpp14).named("rpp14_access"),
    synthesis(rpp14, 0 * U / T, source="Optional nuclear RPP14 input."),
    degradation(rpp14, 0.1 / T, source="Match free POP5 turnover."),
    Pop5Center(protein=free, partial=partial, complete=core),
    SubunitAccess(free=free).named("pop5_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear POP5 input."),
    degradation(free, 0.1 / T, source="Borrow free RPP30 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, partial, rpp14, empty)}


# POP5 (UniProt Q969H6, GO:0004526) supplies the nucleus pool read by Pop5Center.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "POP5", free, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# RPP14 (UniProt O95059, GO:0004526) supplies the nucleus pool read by Pop5Center.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth_rpp14 = expression_sources.replace_supply(
    parts, "RPP14", rpp14, route="nuclear", existing_message=True,
)
parts = expression_birth_rpp14.parts
start.update(expression_birth_rpp14.start)
