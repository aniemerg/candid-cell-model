"""Q7L5A8 GO:0120520. Human FA2H in COS7 cells increased C16
hydroxyceramides. Microsomal activity on C24 depended on NADPH and
its reductase (PMID 15337768). Borrow this dependence for a candidate
free C16 cohort, without claiming direct C16 kinetic measurements.
Treat the reduced electron relay as rapid within active ER enzyme
capacity. Oxygen, water and protons buffered. Track newly hydroxylated
chains before incorporation into other lipids. Assume a 0.5/T rate per
palmitate at unit enzyme and NADPH, half the ACSL1 rate at unit inputs.
The remaining free fraction can still bind FABP1 or support UCP2."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l05_txnrd1 import nadph, nadp


class FattyAcidHydroxylation(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    palmitate: Stock = reads_amount(U)
    nadph: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    hydroxylate = cycle(
        rate=activity * enzyme * palmitate * nadph,
        per_cycle=[spend(1, palmitate), spend(1, nadph), form(1, product), form(1, nadp)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "er_active_fa2h", U)
product = cell.stock(cytosol, "two_hydroxypalmitate", U)
reaction = FattyAcidHydroxylation(
    enzyme=enzyme,
    product=product,
    palmitate=palmitate,
    nadph=nadph,
    nadp=nadp,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (enzyme,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    enzyme: 1 * U,
    product: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=enzyme).named("bl_l05_fa2h_enzyme_access"),
)
