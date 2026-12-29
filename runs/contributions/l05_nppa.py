"""Surface NPR1 competes with soluble cyclase for the same GTP.

P01160 GO:0006182 and GO:0051427. The hormone-bound extracellular
domain structure (Ogawa et al., JBC 279, 28625–28631, 2004) motivates
one mature ANP per dimer. NCBI Gene 4881 supports the cytosolic cyclase
reaction. Track a finite outside pulse under the cytosol interface as
in l10_nak. Ignore peptide processing, clearance and desensitization.
Only free receptor retires. Assume 1 T residence and half occupancy
at 0.5 U free ANP for fixed total receptor. Buffered phosphorylation
and ATP modulation are folded into a unit turnover per T at 1 U GTP."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import proportional, share
from runs.contributions.l10_cyclase import gtp, cgmp
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l09_turnover import Access


class ANPCyclase(Component):
    source = __doc__
    anp: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    cgmp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    catalysis = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(dimer, capacity=ceiling * dimer, grant=proportional)
    engage = cycle(
        rate=association * anp * dimer,
        per_cycle=[spend(1, anp), spend(1, dimer), form(1, bound)], publish_extent=True,
    )
    release = cycle(
        rate=dissociation * bound,
        per_cycle=[spend(1, bound), form(1, anp), form(1, dimer)], publish_extent=True,
    )
    signal = cycle(
        rate=catalysis * bound * gtp,
        per_cycle=[spend(1, gtp), form(1, cgmp), form(1, ppi)], publish_extent=True,
    )


anp = cell.stock(cytosol, "mature_anp_outside", U)
dimer = cell.stock(cytosol, "surface_npr1_dimer", U)
bound = cell.stock(cytosol, "anp_npr1", U)
reaction = ANPCyclase(
    anp=anp,
    dimer=dimer,
    bound=bound,
    gtp=gtp,
    cgmp=cgmp,
    ppi=ppi,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (dimer,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
),
    # Mature ANP is drawn by NPR1 here and by the NPR3 clearance route in
    # l06_npr3. Its one policy sits here with its owner.
    Access(pool=anp).named("mature_anp_outside_access"),
)
start: dict[Stock, Quantity] = {
    anp: 0 * U,
    dimer: 1 * U,
    bound: 0 * U,
}
