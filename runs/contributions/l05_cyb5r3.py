"""P00387 RHEA:46680. Follow the ER membrane form of human
CYB5R3 with cytosolic NADH and ER cytochrome b5. Keep FAD bound
and buffer protons. Distinguish soluble red cell and outer
mitochondrial enzyme. Borrow the NADH midpoint only as a
sensitivity scale from the reference assays in
UniProt P00387 (PMIDs 1400360, 1898726, 8119939). Their
0.5 to 0.6 micromolar range does not establish ER kinetics.

Assume 1 U accessible NADH corresponds to 1 micromolar locally.
At fixed ferric b5 compare SCD1 and SC5D output with CYB5R3
supply and measured-range midpoint changes. Include other b5
reducers. Each NAD+ formed accounts for two reduced b5 molecules.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_sc5d import oxidized, reduced
from runs.contributions.l06_ldh4 import nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ErB5Reduction(Component):
    source = (
        "Assume rapid second electron transfer, 2 U ferric midpoint "
        "and 3/T maximal turnover so unit enzyme and NADH with 2 U "
        "ferric b5 match CYB5R4 at the 0.5 micromolar midpoint."
    )
    enzyme: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    ferrous: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    midpoint = parameter(0.5, within=(0.5, 0.6))
    turnover = parameter(3 / T, nonnegative=True)
    recharge = cycle(
        rate=turnover * enzyme * ferric / (2 * U + ferric) * donor / (midpoint * (1 * U) + donor),
        per_cycle=[move(2, ferric, ferrous), move(1, donor, spent)], publish_extent=True,
    )


active = cell.stock(cytosol, "er_accessible_cyb5r3", U)
parts: tuple[Component, ...] = (
    ErB5Reduction(enzyme=active, ferric=oxidized, ferrous=reduced, donor=nadh, spent=nad),
    synthesis(active, 0 * U / T, source="Conditional ER membrane delivery."),
    degradation(active, 0.02 / T, source="Borrow ER CYB5R4 lifetime of 50 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_cyb5r3 = measured_lifetime("CYB5R3", active)
parts = life_cyb5r3.renew(parts)
start.update(life_cyb5r3.start)
