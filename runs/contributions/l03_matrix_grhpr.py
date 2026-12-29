"""MAR08779 RHEA:10994 Q9UBQ7. doi:10.1152/physrev.00051.2021
supports mitochondrial and cytosolic GRHPR. Select only the matrix
NADPH-dependent branch. Keep C2 glycolate local, separate from
cytosolic hydroxypyruvate reduction and peroxisomal oxidation.
Niu et al PMID 35579278 EV2 Tab3 row 9799 estimate 4.4 million
copies per primary hepatocyte. Active matrix partition is unknown.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_hoga1 import glyoxylate
from runs.contributions.l03_p5cs import nadp, nadph
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixGlyoxylateReduction(Component):
    source = (
        "PMID 16198644 recombinant human GRHPR apparent Km 1.0 mM "
        "glyoxylate and 0.011 mM NADPH. Assume 1 mM/U locally, "
        "independent saturation and 1/T maximum turnover per active "
        "site as in l06_grhpr. Ignore NADH at low competition, buffer H+."
    )
    sites: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    k = parameter(1 / T, nonnegative=True)
    reduce = cycle(rate=k * sites * substrate / (1 * U + substrate) * reduced / (0.011 * U + reduced),
                   per_cycle=[move(1, substrate, product), move(1, reduced, oxidized)], publish_extent=True)


active = cell.stock(matrix, "active_grhpr_sites", U)
glycolate = cell.stock(matrix, "glycolate", U)
route = MatrixGlyoxylateReduction(sites=active, substrate=glyoxylate, product=glycolate,
                                reduced=nadph, oxidized=nadp)
# PMID 29449567 Data 2 row 1887 nondividing human hepatocyte
# half-lives, whole-protein proxy with a local 10 min/T clock.
loss = 0.693147 / (((296.125 + 390.548) / 2) * 6 * T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Follow an optional imported cohort."),
    degradation(active, loss, source="Hepatocyte half-life proxy."),
)
# At fixed HOGA1 input vary matrix GRHPR. Each glycolate retains
# one C2 otherwise accessible to AGXT2 and costs one NADPH.
start: dict[Stock, Quantity] = {active: 0 * U, glycolate: 0 * U}
