"""Optional androgen receptor cohort, restricted to the nuclear pool.

Q9Y252 IPI 767426 (P10275), IDA 767436 and 767441. Human cell studies
in PMC2848969 Fig. 5 connect RNF6 ubiquitination to ARA54 association.
Count a K6/K27 signaling tag as one shared donor package. Preserve tagged
receptor through coactivator exchange. Do not infer transcript output
or degradation from tag abundance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_spop import Tagging, nuclear_donor
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CoactivatorBinding(Component):
    source = (
        "PMID 19345326. Resolve only the tag-dependent component of "
        "association. Count one ARA54 per accessible tagged receptor set. "
        "Assume 1 T association at unit partner and 2 T residence to "
        "allow exchange over the 4 T pulse."
    )
    tagged: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=binding * tagged * available,
        per_cycle=[spend(1, tagged), spend(1, available), form(1, recruited)],
    )
    dissociate = cycle(
        rate=release * recruited,
        per_cycle=[spend(1, recruited), form(1, tagged), form(1, available)],
    )


active = cell.stock(nucleus, "active_rnf6", U)
client = cell.stock(nucleus, "eligible_androgen_receptor", U)
tagged = cell.stock(nucleus, "rnf6_tagged_ar", U)
available = cell.stock(nucleus, "available_ara54", U)
recruited = cell.stock(nucleus, "tagged_ar_ara54", U)
tagging = Tagging(ligase=active, donor=nuclear_donor, client=client, tagged=tagged).named("tag_ar")
binding = CoactivatorBinding(tagged=tagged, available=available, recruited=recruited)
parts: tuple[Component, ...] = (
    tagging, binding,
    synthesis(active, 0.1 * U / T, source="Assume balanced replacement at 1 U."),
    degradation(active, 0.1 / T, source="Borrow 10 T illustrative RNF25 lifetime."),
)
# Add the eligible pulse at fixed donor and vary competing nuclear clients.
# Tagged receptor is free tagged plus recruited. ARA54 is pre-existing here.
start: dict[Stock, Quantity] = {
    active: 1 * U, client: 0 * U, tagged: 0 * U, available: 0.25 * U, recruited: 0 * U,
}
