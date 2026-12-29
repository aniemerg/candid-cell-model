"""MAR03525, PMID 9469587 human fibroblast C11 and C9
acylcarnitines. Follow only the matrix CoA-bound interval.
PMC9090965 supports medium branched LCAD substrates. Select
HADHA/B and the (4R) substrate. J Lipid Res S0022227520319830
supports mitochondrial AMACR conversion of the (2R) product.
Keep peroxisomal AMACR in l06_amacr separate.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l03_acads as ref
from runs.contributions.l03_long_chain import LongHydroxyTransfer, LongSplit, sites, lcad, LcadEntry
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixRacemase(Component):
    source = (
        "Assume equal dilute 1/(U T) coefficients as for peroxisomal "
        "AMACR, preserving a closed racemic equilibrium."
    )
    active: Stock = reads_amount(U)
    r: Stock = reads_amount(U)
    s: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    prepare = flow(source=r, target=s, rate=activity * active * r, publish_total=True)
    return_r = flow(source=s, target=r, rate=activity * active * s, publish_total=True)


active, donor, enoyl, hydroxy, keto, r, s = (
    cell.stock(matrix, name, U) for name in (
        "active_amacr", "4r_8_dimethylnonanoyl_coa", "2e_4r_8_dimethylnonenoyl_coa",
        "3_hydroxy_4r_8_dimethylnonanoyl_coa", "3_oxo_4r_8_dimethylnonanoyl_coa",
        "2r_6_dimethylheptanoyl_coa", "2s_6_dimethylheptanoyl_coa",
    )
)
# Transfer straight-chain C14 activity estimates for this pulse.
# Each C11 consumed yields C9 plus C2, one NADH and two ETF
# radicals. Only the (2S) cohort counts as ready for the next turn.
parts: tuple[Component, ...] = (
    LcadEntry(active=lcad, donor=donor, enoyl=enoyl, oxidized=ref.oxidized,
              radical=ref.radical).named("lcad_branched_c11"),
    LongHydroxyTransfer(enzyme=sites, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                        nad=ref.nad, nadh=ref.nadh).named("hadha_branched_c11"),
    LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=r, c2=ref.acetyl_coa).named("hadhb_branched_c11"),
    MatrixRacemase(active=active, r=r, s=s),
    synthesis(active, 0.05 * U / T, source="Assume balanced matrix AMACR delivery."),
    degradation(active, 0.05 / T, source="Borrow LCAD lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, donor: 0 * U, enoyl: 0 * U, hydroxy: 0 * U, keto: 0 * U, r: 0 * U, s: 0 * U,
}
