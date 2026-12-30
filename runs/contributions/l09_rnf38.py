"""Q9H0F5. PMID 23973461 supports binding and ubiquitination by
nuclear RNF38 isoform 1. Foci were observed with elevated RNF38 in
HEK293T cells. Treat transient sequestration as an optional scenario,
without inferring degradation or a change in transcriptional potency.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l07_jup import p53
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_spop import nuclear_donor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class P53Recognition(PerRecognition):
    source = (
        "Apply only to free p53 sets. Borrow reversible 1/(U T) capture "
        "and 0.5/T dissociation. Assume one nuclear donor package "
        "per modified set at unit transfer coefficient. Hold modified "
        "sets outside promoter access for this short pulse. No chain "
        "length or site multiplicity assigned."
    )


active = cell.stock(nucleus, "active_rnf38_isoform1", U)
bound = cell.stock(nucleus, "rnf38_p53_sets", U)
modified = cell.stock(nucleus, "rnf38_modified_p53_sets", U)
parts: tuple[Component, ...] = (
    P53Recognition(ligase=active, client=p53, bound=bound, package=nuclear_donor, tagged=modified),
    Access(pool=p53).named("free_p53_sets_access"),
    Access(pool=active).named("rnf38_access"),
    Access(pool=bound).named("rnf38_p53_access"),
    synthesis(active, 0 * U / T, source="Conditional nuclear pulse without replenishment."),
    degradation(active, 0.1 / T, source="Assume free 10 T lifetime, occupied ligase protected."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U, modified: 0 * U}


# RNF38 (UniProt Q9H0F5, GO:0061630) supplies the nucleus pool read by P53Recognition.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "RNF38", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
