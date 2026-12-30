"""Q96KN2 RHEA:59360. Teufel et al. PMID 12473676 abstract
reports carnosine Km 1.2 mM for recombinant human CN1 homodimer.
Prefer this over the conflicting micromolar annotation. Exclude
added cadmium and do not assign assay pH optimum to the bath.
Illustrative 1 mM/U gives 1.2 U midpoint. Assume 1/T per active
dimer near saturation. Metal loading implicit and water buffered.

Only extracellular peptide and secreted enzyme pulses. No assumed
export of intracellular CARNS1 product. Follow histidine through
SNAT5 alongside proton exchange and HARS1 charging. Count one
beta-alanine left in the bath per hydrolyzed carnosine."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l08_snat5 import bath


class SerumCarnosinase(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    histidine: Stock = reads_amount(U)
    half = parameter(1.2 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(rate=turnover * active * peptide / (half + peptide),
                      per_cycle=[move(1, peptide, histidine), form(1, beta)],
                      publish_extent=True)


active = cell.stock(cytosol, "outside_active_cndp1_dimer", U)
peptide = cell.stock(cytosol, "outside_carnosine", U)
beta = cell.stock(cytosol, "outside_beta_alanine", U)
reaction = SerumCarnosinase(
    active=active,
    peptide=peptide,
    beta=beta,
    histidine=bath,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    peptide: 0 * U,
    beta: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l05_cndp1_active_access"),
)
