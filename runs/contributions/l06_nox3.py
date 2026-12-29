"""At equal oxygen compare external peroxide available to PXDN
and NADPH use as competent NOX3 varies. One complete dismutation
per oxidized NADPH returns one of two external oxygen equivalents.
Count pending radicals and reduced copper sites before completion.
No coupling to cytosolic or mitochondrial superoxide pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_sod1 import CopperDismutation
from runs.contributions.l05_cp import oxygen
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_pxdn import peroxide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceOxidase(Component):
    source = (
        "Q9HBY0 RHEA:63180 PMID 15824103. Count active membrane "
        "NOX3:p22phox pairs, constitutive component only. Assume "
        "one U oxygen midpoint and one turnover per T at unit "
        "substrates, buffered protons. Lump two electron transfers."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    radical: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    oxidize = cycle(rate=activity * enzyme * donor * gas / (gas + 1 * U),
                    per_cycle=[move(1, donor, spent), move(2, gas, radical)], publish_extent=True)


class ExternalDismutation(CopperDismutation):
    source = (
        "P08294 RHEA:20696 extracellular SOD3. Borrow SOD1 Cu/Zn "
        "site kinetics at equal illustrative units, buffered protons."
    )


active, radical, rest, reduced = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_nox3_cyba", "extracellular_superoxide", "sod3_cu2_sites", "sod3_cu1_sites",
))
parts: tuple[Component, ...] = (
    SurfaceOxidase(enzyme=active, donor=nadph, spent=nadp, gas=oxygen, radical=radical),
    ExternalDismutation(oxidized_site=rest, reduced_site=reduced, radical=radical,
                        gas=oxygen, product=peroxide),
    Access(pool=rest).named("sod3_rest_access"),
    Access(pool=radical).named("external_superoxide_access"),
    *(part for pool in (active, rest) for part in (
        synthesis(pool, 0 * U / T, source="Optional assembled mature enzyme supply."),
        degradation(pool, 0.1 / T, source="Assume 10 T residence and protected reduced sites."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
