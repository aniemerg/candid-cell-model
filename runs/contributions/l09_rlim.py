"""Q9NVW2. PMC6322886 reports atypical K27/K33 BRF1 chains,
reduced BRF1 promoter occupancy at human tRNA-Leu and 5S genes,
and preserved TFIIIB integrity. Model a sensitive tRNA cohort only.
BRF1 here is the nuclear TFIIIB subunit, unrelated to ZFP36L1.
Include the displaced state in both template and BDP1 totals.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_pol3 import template
from runs.contributions.l09_spop import Tagging, nuclear_donor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PromoterRelease(Tagging):
    source = (
        "Assume accessible BRF1 between Pol III cycles and rapid "
        "promoter release on modification. Borrow SPOP 1/(U² T) "
        "tagging scale with one nuclear E2 package per chain. "
        "Track one unloaded template alongside its intact tagged "
        "TFIIIB until rebinding, outside this pulse."
    )


active = cell.stock(nucleus, "active_rlim", U)
displaced = cell.stock(nucleus, "vacated_trna_template_with_released_ub_tfiiib", U)
parts: tuple[Component, ...] = (
    PromoterRelease(ligase=active, donor=nuclear_donor, client=template, tagged=displaced),
    Access(pool=template).named("loaded_trna_template_access"),
    synthesis(active, 0 * U / T, source="Optional RLIM pulse in sensitive promoter context."),
    degradation(active, 0.05 / T, source="Borrow BDP1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, displaced: 0 * U}
