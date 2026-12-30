"""Q8NCW5 RHEA:32215 PMID 27616477. Choose mitochondrial NAXE
and the NADH hydrate pair, excluding secreted protein. Use existing
matrix NAXD with candidate YJEFN3 absent for the comparison.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_yjefn3 import r, s
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class MatrixNAXE(Component):
    source = (
        "PMID 21994945 NADHX equilibrium S:R 55:45. Use low-substrate "
        "rates 1.1 and 0.9 per T at unit enzyme to preserve this ratio "
        "at the existing approximate 1/T scale. Buffer required ions. "
        "Neglect spontaneous interconversion and cyclization over pulse."
    )
    enzyme: Stock = reads_amount(U)
    r_form: Stock = reads_amount(U)
    s_form: Stock = reads_amount(U)
    forward = parameter(1.1 / (U * T), nonnegative=True)
    reverse = parameter(0.9 / (U * T), nonnegative=True)
    provide = flow(source=r_form, target=s_form, rate=forward * enzyme * r_form, publish_total=True)
    return_r = flow(source=s_form, target=r_form, rate=reverse * enzyme * s_form, publish_total=True)


active = cell.stock(matrix, "active_naxe", U)
route = MatrixNAXE(enzyme=active, r_form=r, s_form=s)
# NAXE (UniProt Q8NCW5, RHEA:32215) supplies the matrix pool read by MatrixNAXE.
# Import the chain before a separate matrix maturation step. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "NAXE", active, 0 * U / T,
    source='Optional imported matrix cohort.',
    route="matrix_folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    route, Access(pool=r).named("r_nadhx_access"),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow NAXD 20 T lifetime."),
)
# With R only and unit NAXD, compare one unit NAXE to absence.
# R plus S plus cumulative NADH restored stays constant. Each
# repair spends one ATP at NAXD. Epimerization spends none.
start: dict[Stock, Quantity] = {active: 0 * U}
start.update(expression_birth.start)
