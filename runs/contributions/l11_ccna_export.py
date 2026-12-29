"""Optional S/G2 redistribution before envelope breakdown.
At fixed total preassembled kinase compare FMNL2 phosphorylation
with a cytosolic versus nuclear starting pulse. Count one cyclin
and one CDK1 in each transported unit and in subsequent APC states.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_fmnl2 import enzyme
from runs.contributions.l08_nup98 import resident, primed
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CyclinRedistribution(Component):
    source = (
        "R-HSA-9929533 PMID 33402344 human cyclin A2 cytoplasmic "
        "accumulation at S/G2. Select intact CCNA2-CDK1 as in Reactome. "
        "Represent net efflux of an export-competent nuclear pulse "
        "without assigning a specific exportin. Use retained NUP98 "
        "as functional pore proxy, assume 1 T transit at unit pore "
        "amount. Ignore return during net accumulation. Subsequent "
        "dissociation and turnover remain with FMNL2 and APC modules."
    )
    cargo: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    passage = parameter(1 / (U * T), nonnegative=True)
    export = flow(source=cargo, target=arrived, rate=passage * cargo * (resident + primed),
                  publish_total=True)


nuclear = cell.stock(nucleus, "exportable_ccna2_cdk1", U)
parts: tuple[Component, ...] = (
    CyclinRedistribution(cargo=nuclear, resident=resident, primed=primed, arrived=enzyme),
    # Export here and WEE1 inhibition in l10_cdc25a_ccna both draw on the nuclear pair.
    Access(pool=nuclear).named("nuclear_ccna2_cdk1_access"),
)
start: dict[Stock, Quantity] = {nuclear: 0 * U}
