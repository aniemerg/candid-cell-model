"""R-HSA-2046239. Select matrix FMOD in a juvenile cartilage
scenario only. PMID 8895216 finds age-dependent keratan sulfate
substitution on human articular cartilage fibromodulin. Use one
accessible disulfated terminal reporter per eligible FMOD. Compare
collagen-directed oxidation and GALNS occupancy across uptake rates.
Count one core from matrix through residue and two sulfate equivalents
until the first GALNS cut. Liver totals cannot identify this cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l02_lum import fmod
from runs.contributions.l02_galns_keratan import substrate, lysosome
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibromodulinUptake(Component):
    source = (
        "PMID 15647514 supports lysosomal glycoprotein processing. "
        "Restrict bulk uptake to unbound matrix material. Set to "
        "zero outside the KS-positive scenario. Compare 0.25/T "
        "uptake matching FMOD collagen dissociation. Assume 1 T "
        "endosome transit and rapid exposure of one chain end, "
        "lumping transport work and prior trimming. No assignment "
        "of receptor or core cleavage specificity."
    )
    matrix: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    reporter: Stock = reads_amount(U)
    uptake = parameter(0 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=matrix, target=internal, rate=uptake * matrix)
    expose = cycle(rate=transit * internal,
                   per_cycle=[move(1, internal, residual), form(1, reporter)],
                   publish_extent=True)


internal = cell.stock(cytosol, "endosomal_keratan_fmod", U)
residual = cell.stock(lysosome, "lysosomal_fmod_core_equivalents", U)
parts: tuple[Component, ...] = (
    FibromodulinUptake(matrix=fmod, internal=internal, residual=residual, reporter=substrate),
    Access(pool=fmod).named("matrix_fmod_access"),
)
start: dict[Stock, Quantity] = {internal: 0 * U, residual: 0 * U}
