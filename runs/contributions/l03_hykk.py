"""A2RU49 RHEA:19049 and Q8IUZ5, PMID 22241472. Select soluble
(5R)-5-hydroxy-L-lysine after protein breakdown, never a collagen-
bound residue. Recombinant human HYKK substrate Km was 7.6 micromolar
at 0.2 mM GTP, versus 280 micromolar at 2 mM ATP. Represent only the
GTP-supported route and follow the phosphate through PHYKPL.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HydroxylysineDecay(Component):
    source = (
        "For sensitivity assume 10 micromolar/U hydroxylysine, giving "
        "0.76 U. Extrapolate the fixed-GTP half response with separable "
        "unit GTP half saturation. Select unit turnover/T and unit-input "
        "1/T cleavage for a resolvable intermediate. Assume PLP-loaded "
        "lyase and buffered water and protons."
    )
    kinase: Stock = reads_amount(U)
    lyase: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    half = parameter(0.76 * U, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(
        rate=turnover * kinase * amino / (half + amino) * donor / (1 * U + donor),
        per_cycle=[spend(1, amino), spend(1, donor), form(1, intermediate), form(1, spent)],
        publish_extent=True,
    )
    split = cycle(
        rate=cleavage * lyase * intermediate,
        per_cycle=[spend(1, intermediate), form(1, aldehyde), form(1, nitrogen), form(1, phosphate)],
        publish_extent=True,
    )


kinase, lyase, amino, intermediate, aldehyde = (
    cell.stock(cytosol, name, U) for name in (
        "active_hykk", "plp_phykpl", "free_5r_hydroxylysine",
        "5_phosphohydroxylysine", "aminoadipate_semialdehyde",
    )
)
route = HydroxylysineDecay(kinase=kinase, lyase=lyase, amino=amino, intermediate=intermediate,
                            donor=gtp, spent=gdp, aldehyde=aldehyde, nitrogen=ammonium,
                            phosphate=phosphate_c)
parts: tuple[Component, ...] = (route, *(
    rule for enzyme in (kinase, lyase) for rule in (
        synthesis(enzyme, 0.05 * U / T, source="Balance unit active cytosolic enzyme supply."),
        degradation(enzyme, 0.05 / T, source="Assume 20 T lifetime relative to 1 T processing."),
    )
))
# At unit input vary HYKK and compare GTP access by guanylate cyclase.
# GDP made here equals remaining intermediate plus phosphate released.
start: dict[Stock, Quantity] = {
    kinase: 1 * U, lyase: 1 * U, amino: 0 * U, intermediate: 0 * U, aldehyde: 0 * U,
}
