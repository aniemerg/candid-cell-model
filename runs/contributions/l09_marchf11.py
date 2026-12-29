"""An optional TGN membrane tracer for MARCHF11-dependent sorting.

A6NNE9. PMID 17604280 motivates TGN-to-multivesicular trafficking.
PMID 22075566 supports ubiquitination and lysosomal delivery of
SAMT family proteins in mouse spermatids. Use an accessible human
membrane client pulse as a proxy without naming an orthologue.
Assume delivery to the shared ESCRT-II versus retrieval decision.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l11_vps26b import eligible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TgnSorting(Component):
    source = (
        "Pool vesicle formation and arrival with permissive machinery. "
        "Borrow a 1 T transit as for MYLIP. One tagged client represents "
        "one endosomal cargo equivalent bearing one donor package."
    )
    tagged: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    deliver = flow(source=tagged, target=cargo, rate=transit * tagged, publish_total=True)


active = cell.stock(cytosol, "tgn_active_marchf11", U)
client = cell.stock(cytosol, "tgn_marchf11_eligible_clients", U)
tagged = cell.stock(cytosol, "tgn_marchf11_tagged_clients", U)
tag = Tagging(ligase=active, client=client, donor=donor, tagged=tagged).named("marchf11_tag")
parts: tuple[Component, ...] = (
    tag, TgnSorting(tagged=tagged, cargo=eligible),
    synthesis(active, 0 * U / T, source="Tissue-restricted vesicular cohort only."),
    degradation(active, 0.1 / T, source="Borrow MYLIP 10 T lifetime."),
)
# Compare endosomal delivery to lysosomes at fixed ESCRT-II input.
# Add client and tagged to the endosomal balance before convergence.
start: dict[Stock, Quantity] = {active: 0 * U, client: 0 * U, tagged: 0 * U}
