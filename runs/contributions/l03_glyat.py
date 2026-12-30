"""Human-GEM MAR03771. Choose GLYAT Q6IB77 in a hepatic
matrix cohort. Comput Struct Biotechnol J S2001037023000430
reports recombinant isovaleryl-CoA conjugation. Keep GLYATL1
glutamine activity separate. Buffer H+ in both directions.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_aadat import glycine
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l05_dbt import product as isovaleryl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycineConjugation(Component):
    source = (
        "Approximate the local response by mass action despite reported "
        "cooperativity. Borrow GLYATL1 unit coefficient. Keep the GEM "
        "reverse flux with assumed 1% relative coefficient to favor "
        "thioester consumption. No measured equilibrium constant."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    forward = parameter(1 / (U * U * T), nonnegative=True)
    reverse = parameter(0.01 / (U * U * T), nonnegative=True)
    attach = cycle(rate=forward * enzyme * ester * amino,
                   per_cycle=[move(1, ester, free), move(1, amino, conjugate)], publish_extent=True)
    recover = cycle(rate=reverse * enzyme * conjugate * free,
                    per_cycle=[move(1, free, ester), move(1, conjugate, amino)], publish_extent=True)


active = cell.stock(matrix, "active_glyat", U)
conjugate = cell.stock(matrix, "isovalerylglycine", U)
parts: tuple[Component, ...] = (
    GlycineConjugation(enzyme=active, ester=isovaleryl, amino=glycine, conjugate=conjugate, free=coa),
    Access(pool=isovaleryl).named("matrix_isovaleryl_access"),
    Access(pool=glycine).named("matrix_glycine_access"),
    synthesis(active, 0 * U / T, source="Conditional hepatic cohort."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime without transferring GLYATL1 measurements."),
)
# One net conjugate withholds one glycine from ALAS1 and one
# isovaleryl group from IVD, releasing one CoA for matrix PDH.
start: dict[Stock, Quantity] = {active: 0 * U, conjugate: 0 * U}


# GLYAT (UniProt Q6IB77, RHEA:19869) supplies the matrix pool read by GlycineConjugation.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "GLYAT", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
