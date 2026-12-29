"""Partition ATP7A-delivered copper between pro-LOX and DBH.

At fixed optional ATP7A, buffered copper donor and apo-DBH pulses,
compare DBH metalation and BMP1 substrate supply with or without
secretory apo-pro-LOX. Do not also seed extracellular precursor when
tracking this cohort. Count one copper per pro-LOX or active LOX,
two per active DBH and include copper leaving with degraded LOX.
Keep the pre-existing ATP cost entirely in l07_dbh.transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l07_dbh import delivered
from runs.contributions.l09_bmp1 import precursor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CopperCapture(Component):
    source = (
        "Q04656 row 369023 and RHEA:25792 for existing transport. "
        "PMID 30890638 supports ATP7A dependence of LOX activity in "
        "mammalian cells. Assume one Cu per secreted proenzyme, efficient "
        "cofactor maturation and fast secretion after binding. Use the "
        "DBH secretory ledger and illustrative 1 T loading scale at unit "
        "inputs. Cap shared Cu access at 3/T to cover one LOX and two "
        "DBH copper equivalents at unit pools. Finite precursor pulse."
    )
    copper: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    access = share(copper, capacity=limit * copper, grant=proportional)
    mature = cycle(
        rate=loading * copper * apo,
        per_cycle=[spend(1, copper), spend(1, apo), form(1, secreted)],
        publish_extent=True,
    )


apo = cell.stock(cytosol, "secretory_apo_prolox", U)
route = CopperCapture(copper=delivered, apo=apo, secreted=precursor)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {apo: 0 * U}
