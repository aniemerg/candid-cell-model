"""Does SAPCD2 take cortical LGN sets away from NuMA?

Q86UD0 (SAPCD2) and P81274 (GPSM2/LGN). PMID 26766442 (Chiu et al.,
Dev Cell 2016;36(1):50-62, doi 10.1016/j.devcel.2015.12.016) reports
SAPCD2 as an LGN-interacting protein that negatively regulates LGN
localisation at the cell cortex "likely by competing with NuMA for its
binding", and shows that loss of SAPCD2 randomises spindle orientation,
disrupts cyst morphogenesis in three-dimensional culture and triples
terminal asymmetric divisions in the developing mouse retina. Measured
there: the interaction, the loss of cortical LGN, the spindle and
division phenotypes. Not resolved there: the SAPCD2 domain involved,
whether Gai binding is affected, and any rate or affinity.

Consequence modelled. The cortical docking unit already exists as
cortical_gpsm2_gai_gdp_sets, declared in l12_numa1 and assembled from
GPSM2 and Gai1-GDP in l12_gpsm2. l12_numa1 CorticalMotor.dock spends
one such set per NuMA dimer and then loads one dynein and one dynactin
from the shared l11_dynactin pools. SAPCD2 binds the same sets and
withholds them, so what another component sees is fewer NuMA-competent
cortical sets, less cortical_gpsm2_numa, less
cortical_numa_dynein_dynactin, and correspondingly more mitotic NuMA
dimers and more free dynein and dynactin left for the other users of
those pools. This is the asked-for change in the amount available at a
site another mechanism uses, and it is conditional on cell state in the
only way the evidence supports: the sets exist only on the mitotic
cortex after nuclear envelope breakdown, so with no mitotic supply the
arm is inert. No cell-cycle gate is imposed beyond that, because the
paper reports none.

Approximations. One SAPCD2 per set is a modelling choice: a set carries
two GPSM2 and two Gai1-GDP positions by the l12_gpsm2 convention, and
the paper does not resolve how many LGN TPR surfaces must be occupied,
so occluding one position is taken as enough to stop the set counting
as a NuMA docking unit. While occluded, a set is also withheld from the
CorticalPair split in l12_gpsm2, so SAPCD2 holds the pair together; the
paper's loss of cortical LGN is represented as a loss of NuMA-competent
cortical sets, not as LGN leaving the membrane, since this cell has no
separate membrane LGN pool. The effective SAPCD2 supply and first-order
loss stand in for a missing SAPCD2 translation route and absorb its
unknown mitotic abundance; the retina division phenotype is a tissue
outcome and sets no rate here.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_numa1 import cortex
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CorticalOcclusion(Component):
    """Competitive occupancy of the NuMA surface on a cortical LGN set.

    Borrowed: association 1/(U T) and 2 T residence are the same
    capture and release constants l12_numa1 uses for NuMA at this
    surface, so at equal abundance the two partners split the sets
    evenly. That even split is the minimal reading of "competing with
    NuMA for its binding" and is the first value to replace once a
    measured affinity for either contact exists. Assumed: a single
    reversible step with no nucleotide or kinase input.
    """
    factor: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    occlude = cycle(rate=capture * factor * sites,
                    per_cycle=[move(1, factor, blocked), spend(1, sites)], publish_extent=True)
    vacate = cycle(rate=release * blocked,
                   per_cycle=[move(1, blocked, factor), form(1, sites)])


free = cell.stock(cytosol, "available_sapcd2", U)
blocked = cell.stock(cytosol, "sapcd2_gpsm2_gai_gdp_sets", U)
parts: tuple[Component, ...] = (
    CorticalOcclusion(factor=free, sites=cortex, blocked=blocked).named("l12_sapcd2_lgn_occlusion"),
    Access(pool=free).named("l12_sapcd2_access"),
    Access(pool=blocked).named("l12_sapcd2_occluded_access"),
    synthesis(free, 0 * U / T, source="Optional mitotic SAPCD2 cohort; no translation route exists "
              "for Q86UD0 in this cell, and no copies/cell record was supplied."),
    degradation(free, 0.05 / T, source="Assume a 20 T free lifetime, the convention used for the "
                "other unsupplied cortical factors here. Not a measured SAPCD2 half-life."),
)
# cortical_gpsm2_gai_gdp_sets already carries its one allocation policy
# (cortex_gpsm2_access), so this module adds none for it.
# Compare cortical NuMA, cortical dynein loading and free dynein across
# SAPCD2 input at fixed GPSM2, Gai1-GDP and NuMA supply.
start: dict[Stock, Quantity] = {free: 0 * U, blocked: 0 * U}
