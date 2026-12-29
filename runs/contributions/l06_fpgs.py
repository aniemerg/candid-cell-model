"""Compare first-extension flux with SHMT1 turnover at equal glutamate input.

Use only in a monoglutamate THF pulse. The diglutamate is a distinct retained
product awaiting tail-specific downstream handling, not destroyed folate.
Count one THF core and one additional glutamate per product.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_shmt1 import thf
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TailExtension(Component):
    source = (
        "Q05932 rows 372281-3, PMID 3619447 (human liver cytosol, reduced "
        "folate Km range 3-7 micromolar). EC 6.3.2.17 ligation spends ATP "
        "to ADP and phosphate. Use separable saturation with assumed 1 U "
        "half scales and one addition/T per enzyme at saturation. No U to "
        "molar mapping. THF and glutamate access follow l01_ftcd and l05_tat."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    extend = cycle(
        rate=turnover * enzyme * (acceptor / (acceptor + 1 * U))
             * (donor / (donor + 1 * U)) * (atp / (atp + 1 * U)),
        per_cycle=[move(1, acceptor, product), spend(1, donor),
                   move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "fpgs_active", U)
extended = cell.stock(cytosol, "tetrahydrofolate_diglutamate", U)
ligation = TailExtension(enzyme=active, acceptor=thf, donor=glutamate, product=extended,
                         atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(active, 0 * U / T, source="Optional cytosolic FPGS cohort only.")
loss = degradation(active, 0.05 / T, source="Assume 20 T active lifetime.")
parts: tuple[Component, ...] = (ligation, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, extended: 0 * U}
