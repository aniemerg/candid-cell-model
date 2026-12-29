"""Compare alkenyl-PE and arachidonoyl-PC remodeling with a finite
ACBD6 site pulse. Bound ligand retains both its chain and its CoA.
Only transfer from a free donor releases CoA to the shared pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_fads1 import acyl
from runs.contributions.l06_scd5 import oleoyl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DonorBuffer(Component):
    source = (
        "PMID 18268358 recombinant human ACBD6 oleoyl-CoA apparent "
        "binding constant 3.5 micromolar. PMC4583085 donor limitation "
        "in LPCAT1 assays. Extrapolate free donor dependence to LPEAT2 "
        "and LPCAT3, no direct inhibition assigned. Use accessible site "
        "equivalents because binding stoichiometry is unresolved. "
        "Assume 10 micromolar/U giving 0.35 U midpoint, twofold weaker "
        "arachidonoyl binding per Q9BR61 preference, common 1/(U T) "
        "encounter comparable to remodeling. Closed cytosolic sites."
    )
    site: Stock = reads_amount(U)
    c18: Stock = reads_amount(U)
    c20: Stock = reads_amount(U)
    bound18: Stock = reads_amount(U)
    bound20: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    kd18 = parameter(0.35 * U, nonnegative=True)
    kd20 = parameter(0.7 * U, nonnegative=True)
    bind18 = cycle(rate=encounter * site * c18, per_cycle=[move(1, site, bound18), spend(1, c18)])
    bind20 = cycle(rate=encounter * site * c20, per_cycle=[move(1, site, bound20), spend(1, c20)])
    free18 = cycle(rate=encounter * kd18 * bound18, per_cycle=[move(1, bound18, site), form(1, c18)])
    free20 = cycle(rate=encounter * kd20 * bound20, per_cycle=[move(1, bound20, site), form(1, c20)])


site, bound18, bound20 = states = tuple(
    cell.stock(cytosol, name, U) for name in ("free_acbd6_sites", "acbd6_oleoyl_coa", "acbd6_arachidonoyl_coa")
)
parts: tuple[Component, ...] = (
    Access(pool=site).named("acbd6_donor_choice"),
    DonorBuffer(site=site, c18=oleoyl, c20=acyl, bound18=bound18, bound20=bound20),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
