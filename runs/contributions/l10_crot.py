"""Select a straight C10 input for the ACOX1-HSD17B4-ACAA1 route.
Its shortened product is octanoyl-CoA in this pulse only. Starting
with some free CoA, CROT can replenish the CoA needed for additional
ACAA1 cleavages. Track one C8 group and one carnitine per ester.
No implicit mitochondrial delivery or new carnitine supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l08_acot4 import shortened, coa
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeroxisomalCarnitineTransfer(Component):
    source = (
        "Q9UKG9 RHEA:17177 for C8 specificity. PMID 10486279 "
        "supports human peroxisomal acyl transfer but studied a "
        "branched product. Assume forward transfer at low ester "
        "and match ACAA1 dilute rate at unit inputs. No conversion "
        "of hepatocyte turnover hours (PMID 29449567) to T."
    )
    enzyme: Stock = reads_amount(U)
    octanoyl: Stock = reads_amount(U)
    carnitine: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * octanoyl * carnitine,
                     per_cycle=[move(1, octanoyl, coa), move(1, carnitine, ester)],
                     publish_extent=True)


active = cell.stock(peroxisome, "active_crot", U)
carnitine = cell.stock(peroxisome, "carnitine", U)
ester = cell.stock(peroxisome, "octanoylcarnitine", U)
route = PeroxisomalCarnitineTransfer(enzyme=active, octanoyl=shortened,
                                     carnitine=carnitine, ester=ester, coa=coa)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional C10 shortening pulse only."),
    degradation(active, 0.05 / T, source="Borrow illustrative ACAA1 lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, carnitine: 0 * U, ester: 0 * U}
