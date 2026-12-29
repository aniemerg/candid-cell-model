"""Q96N19. Gan et al. PMID 31036939 and PMC7467212
report lysosomal localization and increased mTOR translocation
for GPR137 in overexpression experiments. Transfer only direction
to an optional lysosomal population. Rag dependence is borrowed
from GPR137B. Do not assign nucleotide exchange or direct binding.
At fixed leucine compare message access below and at saturation
of the l11_rragc cap. Preserve one mTORC1 per translocation.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_gator import gtp, soluble, active
from runs.contributions.l09_rheb import loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Gpr137Recruitment(Component):
    source = (
        "Assume saturable increase in productive Rag and Rheb-GTP "
        "encounters, half maximal at 1 U GPR137. Limit the added "
        "unit-input request to half the l06_gator coefficient. "
        "Shared soluble allocation still requires RagC-GDP."
    )
    regulator: Stock = reads_amount(U)
    rag: Stock = reads_amount(U)
    rheb: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    increase = parameter(1 / (U * U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    recruit = flow(source=mobile, target=surface,
                   rate=increase * rag * rheb * mobile * regulator / (midpoint + regulator),
                   publish_total=True)


protein = cell.stock(cytosol, "lysosomal_gpr137", U)
parts: tuple[Component, ...] = (
    Gpr137Recruitment(regulator=protein, rag=gtp, rheb=loaded, mobile=soluble, surface=active),
    synthesis(protein, 0 * U / T, source="Optional competent lysosomal cohort."),
    degradation(protein, 0.05 / T, source="Borrow 20 T GATOR1 lifetime."),
)
start: dict[Stock, Quantity] = {protein: 0 * U}
