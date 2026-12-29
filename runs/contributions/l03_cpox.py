"""P36551 RHEA:18257 PMID 16176984. IMS CPOX removes two
propionate carboxyls from coproporphyrinogen III to form vinyl
groups. Track completed turnovers with the mono-decarboxylated
intermediate implicit. Use the PPOX mitochondrial oxygen convention
and rapidly mixed mitochondrial CO2. Buffer water and protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_ppox import precursor, oxygen
from runs.contributions.l10_idh3 import co2
from runs.contributions.l10_urod import copro3
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoproporphyrinogenEntry(Component):
    source = (
        "Assume net inward 1 T delivery during biosynthesis. Transport "
        "identity unresolved. ABCB6 oxidized cargo is distinct. Borrow "
        "PPOX 1 U midpoints and saturated 1/T turnover for comparison."
    )
    cyt: Stock = reads_amount(U)
    ims: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    delivery = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    import_ring = flow(source=cyt, target=ims, rate=delivery * cyt, publish_total=True)
    oxidize = cycle(
        rate=turnover * active * ims / (1 * U + ims) * oxygen / (1 * U + oxygen),
        per_cycle=[move(1, ims, product), spend(1, oxygen), form(2, gas)], publish_extent=True,
    )


active = cell.stock(matrix, "ims_active_cpox", U)
inside = cell.stock(matrix, "ims_coproporphyrinogen_iii", U)
route = CoproporphyrinogenEntry(cyt=copro3, ims=inside, active=active, oxygen=oxygen,
                                product=precursor, gas=co2)
# Mathieson PMID 29449567 Data 2 row 1010 human hepatocytes,
# mean of 143.051 and 142.673 h, using local ACSF2 10 min/T.
loss = 0.693147 / (142.862 * 6 * T)
parts: tuple[Component, ...] = (
    route, synthesis(active, loss * (1 * U), source="Assume unit mature CPOX balance."),
    degradation(active, loss, source="Borrow hepatocyte CPOX turnover above."),
)
# At fixed UROD delivery vary CPOX and compare FECH and ALAS1 turnover.
# One C36 ring yields C34 plus two CO2. CPOX and PPOX together spend
# four oxygen per ring reaching FECH.
start: dict[Stock, Quantity] = {active: 1 * U, inside: 0 * U}
