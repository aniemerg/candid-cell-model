"""R-HSA-5693807. Lysosomal alpha1,6 core fucose before AGA.

PMC9522329 N-glycan discussion and PMC8422078 salvage. Select the
residual Fuc-GlcNAc-Asn cohort after peptide and outer-chain removal.
Avoid inferring which ASGR ligands carry core fucose. FUCA1 P04066
already has delivery and loss in l09_fuca1. Total hepatocyte copies
279000 (PMID 35579278) cannot identify mature accessible sites.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_aga import substrate
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_fuca1 import active, lumen
from runs.nuclear_inventory import cell


class CoreFucoseRelease(Component):
    source = (
        "Reserve one mature FUCA1 unit per core during hydrolysis. "
        "Borrow lipid 1/(U T) encounter scale and assume committed "
        "1 T processing. Free enzyme remains visible to lipid turnover. "
        "Share free sites with degradation at two pools/T. Water buffered."
    )
    free: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    fucose: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    bind = cycle(rate=binding * free * core, per_cycle=[move(1, core, engaged), spend(1, free)])
    cleave = cycle(rate=turnover * engaged,
                   per_cycle=[move(1, engaged, residual), form(1, free), form(1, fucose)],
                   publish_extent=True)


core = cell.stock(lysosome, "fuc_glcnac_asparagine", U)
engaged = cell.stock(lysosome, "fuca1_fuc_glcnac_asparagine", U)
parts: tuple[Component, ...] = (
    CoreFucoseRelease(free=active, core=core, engaged=engaged, residual=substrate, fucose=lumen),
)
# Compare lipid cleavage and AGA-derived ammonium with a 1 U core
# pulse. Count engaged once in both FUCA1 and core totals. Release
# one salvageable fucose and one AGA substrate per cleavage.
start: dict[Stock, Quantity] = {core: 0 * U, engaged: 0 * U}
