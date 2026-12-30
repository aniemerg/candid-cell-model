"""Allocate RPP38 between nuclear precursor sets before POP7 recruitment.

P78345, PMID 30454648 human RNase P RNA contacts, PMID 28115465
MRP membership. Use one RPP38 per RNA. This ordering is an accounting
assumption for extra assembly pulses, with stable incorporation. Preloaded
sets including the starting enzymes already contain their RPP38.
At equal input of both RNAs, POP7 and RPP25, compare leader removal
and post-A1 separation with limiting versus excess RPP38. Count each
incorporated subunit through P3 loading, RPP40 and RMP24 exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l04_rpp40 import SubunitAccess
from runs.contributions.l06_pop7 import first, second
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Rpp38Recruitment(Component):
    source = "Borrow POP7 association scale equally for both nuclear RNA substrates."
    protein: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * protein * partners,
                    per_cycle=[move(1, partners, loaded), spend(1, protein)], publish_extent=True)


protein = cell.stock(nucleus, "free_rpp38", U)
p = cell.stock(nucleus, "rnase_p_before_rpp38_p3_rpp40", U)
mrp = cell.stock(nucleus, "mrp_before_rpp38_p3_rpp40", U)
parts: tuple[Component, ...] = (
    Rpp38Recruitment(protein=protein, partners=p, loaded=first).named("rpp38_p"),
    Rpp38Recruitment(protein=protein, partners=mrp, loaded=second).named("rpp38_mrp"),
    SubunitAccess(free=protein).named("rpp38_access"),
    synthesis(protein, 0 * U / T, source="Optional nuclear arrival as for POP7."),
    degradation(protein, 0.1 / T, source="Borrow RPP40 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (protein, p, mrp)}


# RPP38 (UniProt P78345, GO:0004526) supplies the nucleus pool read by Rpp38Recruitment.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "RPP38", protein, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
