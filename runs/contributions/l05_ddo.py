"""Q99489 RHEA:12512, human D-aspartate oxidase. PMIDs
31914658 and 32553892 report D-aspartate Km 1.05 mM at
25 degrees C and pH 8.3. At assumed local substrate scale
1 mM/U use 1.05 U. PMID 9163533 gives an alternative 2.7 mM
at pH 8.3. Neither is an in-cell estimate. Assume 1/T per FAD
enzyme at saturating substrate and 1 U oxygen, buffered water.

Select a renal peroxisome pulse with substrate already inside.
Keep D-aspartate separate from L-aspartate. Hold carbon and
ammonium products locally over this pulse. Compare ACOX1 output,
catalase turnover and PRDX1 input. One oxygen yields one peroxide
and one four-carbon skeleton remains per deamination."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l05_catalase import peroxisome, oxygen, peroxide


class AspartateOxidation(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxaloacetate: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    half = parameter(1.05 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(rate=activity * active * oxygen * substrate / (half + substrate),
                    per_cycle=[move(1, substrate, oxaloacetate), move(1, oxygen, peroxide),
                               form(1, ammonium)], publish_extent=True)


active = cell.stock(peroxisome, "active_fad_ddo", U)
substrate = cell.stock(peroxisome, "d_aspartate", U)
oxaloacetate = cell.stock(peroxisome, "oxaloacetate", U)
ammonium = cell.stock(peroxisome, "ammonium", U)
reaction = AspartateOxidation(
    active=active,
    substrate=substrate,
    oxaloacetate=oxaloacetate,
    ammonium=ammonium,
    oxygen=oxygen,
    peroxide=peroxide,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    substrate: 0 * U,
    oxaloacetate: 0 * U,
    ammonium: 0 * U,
}
