"""Reactome R-HSA-8866105. Hydrolysis of the first TTLL7 branch.

PMID 21074048 supports CCP5 (AGBL5) removal of branching glutamate.
Borrow the murine substrate class for the human enzyme. No pool for
longer chains or detyrosinated alpha-tubulin is implied. Compare
VGLUT1 loading with and without CCP5 at fixed initial glutamate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l08_ttll7 import bare, marked, glutamate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BranchRemoval(Component):
    source = (
        "Assume zinc-loaded CCP5 and rapid access to the same lattice "
        "sites as TTLL7. In the dilute limit match the TTLL7 forward "
        "1/T hazard at unit inputs. Buffer water and protons. ATP "
        "spent on installation remains spent after hydrolysis."
    )
    enzyme: Stock = reads_amount(U)
    branch: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    remove = cycle(rate=activity * enzyme * branch,
                   per_cycle=[move(1, branch, acceptor), form(1, glu)], publish_extent=True)


active = cell.stock(cytosol, "active_agbl5", U)
reaction = BranchRemoval(enzyme=active, branch=marked, acceptor=bare, glu=glutamate)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Assume supply balanced at one active U."),
    degradation(active, 0.05 / T, source="Borrow 20 T TTLL7 lifetime."),
)
# Bare + marked is fixed. Net glutamate cost equals the change in marked
# sites. Phosphate production instead follows cumulative TTLL7 extent.
start: dict[Stock, Quantity] = {active: 1 * U}


# AGBL5 (UniProt Q8NDL9, RHEA:60152) supplies the cytosol pool read by BranchRemoval.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "AGBL5", active, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
