"""Three methyl transfers couple ER phosphatidylcholine and SAM demand.

R03 Q9UBM1 735850 and 735847. PMID 12431977 human liver fractionation
locates activity in ER and mitochondria-associated membranes. Resolve
each methylation so SAM exhaustion can strand intermediates. Assume
rapid PE scrambling as in l01_erdj8 and nucleocytosolic SAM equilibration
as in l11_putrescine. PC feeds the same ER pool used by PITPNA and LRAT.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_pitpna import er_pc
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l12_pigg import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PemTransfer(Component):
    source = (
        "Q9UBM1, EC 2.1.1.17 and 2.1.1.71. Assume dilute encounters "
        "with equal 1 T methylation times at unit enzyme and SAM. One "
        "lipid retained and one SAH formed per step. Protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    add = cycle(
        rate=turnover * enzyme * lipid * donor,
        per_cycle=[move(1, lipid, product), move(1, donor, spent)], publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_pemt", U)
mono = cell.stock(cytosol, "er_monomethyl_pe", U)
di = cell.stock(cytosol, "er_dimethyl_pe", U)
steps = tuple(
    PemTransfer(enzyme=active, lipid=a, product=b, donor=sam, spent=sah).named(f"pemt_{i}")
    for i, (a, b) in enumerate(((donor, mono), (mono, di), (di, er_pc)), 1)
)
supply = synthesis(active, 0.02 * U / T, source="Steady ER insertion at unit enzyme.")
loss = degradation(active, 0.02 / T, source="Assume slow turnover on the DEGS2 scale.")
parts: tuple[Component, ...] = (*steps, supply, loss)
# Illustrative liver context with unit active PEMT and no prior intermediates.
start: dict[Stock, Quantity] = {active: 1 * U, mono: 0 * U, di: 0 * U}
