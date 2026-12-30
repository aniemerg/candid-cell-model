"""Follow one initially accessible N terminus per new tubulin dimer.

Vary NAT9 at fixed donor and tubulin pulse. Compare NAA80 acetylation
and IFT74 supply. Unmodified dimers can also enter the existing soluble
pool. The acetylated subset is counted by transfer extent once identity
merges. Each transfer returns one free CoA.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l01_naa80 import donor, coa
from runs.contributions.l06_ift74 import soluble
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TubulinAcetylation(Component):
    source = (
        "Q9BTE0 row 652060 (EXP), RHEA:69607. PMID 33479178 includes "
        "tubulin N-terminal peptide assays and Drosophila stabilization "
        "independent of acetyl-CoA binding. Extrapolate an accessible "
        "methionine on one chain per supplied dimer. No direct effect of "
        "acetylation on polymerization assumed. One-pass presentation "
        "before soluble release prevents repeated modification. Assume "
        "equal competing hazards at unit enzyme and donor, H+ buffered."
    )
    enzyme: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * exposed * donor,
        per_cycle=[move(1, exposed, available), move(1, donor, released)], publish_extent=True,
    )
    bypass = flow(source=exposed, target=available, rate=escape * exposed, publish_total=True)


active = cell.stock(cytosol, "active_nat9", U)
exposed = cell.stock(cytosol, "nat9_accessible_tubulin_dimers", U)
reaction = TubulinAcetylation(enzyme=active, exposed=exposed, available=soluble,
                              donor=donor, released=coa)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume effective cytosolic expression."),
    degradation(active, 0.1 / T, source="Assume tenfold slower retirement than dimer escape."),
)
# No pulse until supplied. Unit enzyme is a synthetic starting amount.
start: dict[Stock, Quantity] = {active: 1 * U, exposed: 0 * U}


# NAT9 (UniProt Q9BTE0, RHEA:69607) supplies the cytosol pool read by TubulinAcetylation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "NAT9", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
