"""One Golgi NDST3 pool performs two successive modifications.

R03 O95803 IDA 92176 and 92172, RHEA:70587 and RHEA:21980.
PMID 9915799 and NCBI CDD cd33981 support dual activity with weaker
sulfotransferase activity. Count sites on pre-existing chains, omitting
chain order, processivity, other isoforms and Golgi exit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_gal3st1 import paps, pap
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.protein_turnover import degradation, synthesis


class HeparanModification(Component):
    source = (
        "Use unsaturated rates and the existing PAPS allocation. Assume "
        "one unit of enzyme deacetylates at 1/T and sulfates at one fifth "
        "of that hazard at 1 U PAPS. The ratio encodes a qualitative rank, "
        "not an assay value. Buffer protons and water, retain Golgi acetate."
    )
    active: Stock = reads_amount(U)
    acetylated: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(0.2 / (U * U * T), nonnegative=True)
    expose = cycle(
        rate=hydrolysis * active * acetylated,
        per_cycle=[spend(1, acetylated), form(1, free), form(1, acetate)], publish_extent=True,
    )
    modify = cycle(
        rate=transfer * active * free * donor,
        per_cycle=[spend(1, free), spend(1, donor), form(1, sulfate), form(1, spent)],
        publish_extent=True,
    )


active = golgi_stock("active_ndst3")
acetylated = golgi_stock("heparan_glcnac")
free = golgi_stock("heparan_free_amine")
sulfate = golgi_stock("heparan_n_sulfate")
acetate = golgi_stock("acetate")
processing = HeparanModification(
    active=active, acetylated=acetylated, free=free, sulfate=sulfate,
    acetate=acetate, donor=paps, spent=pap,
)
parts: tuple[Component, ...] = (
    processing,
    synthesis(active, 0.05 * U / T, source="Assume balanced supply of mature Golgi enzyme."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime as for Golgi glycan processing."),
)
# Add an acetylated cohort to compete with lipid and protein sulfation.
start: dict[Stock, Quantity] = {
    active: 1 * U, acetylated: 0 * U, free: 0 * U, sulfate: 0 * U, acetate: 0 * U,
}
