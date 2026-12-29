"""R-HSA-5362386. PMC4049591 identifies one N-glycan on human
SHH, C-terminal to the autoproteolysis site. Select a cotranslational
OST-A encounter as an assumption. Pass the resulting intact precursor
to l11_shh for cholesterolysis. Its HRD1-bound C product carries the
glycan, while the signaling N product proceeds to HHAT without it.
No assertion that all SHH processing requires this site. Compare
CDH1 miss frequency and palmitoyl-CoA use across nascent SHH pulses.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_ost import donor, carrier
from runs.contributions.l06_osta import active
from runs.contributions.l11_shh import precursor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HedgehogSite(Component):
    source = (
        "Borrow CDH1 1/(U T) recruitment and lipid-linked transfer. "
        "Select chains with accessible site and prior translation "
        "capacity supplied. Assume rapid maturation after transfer "
        "and retain one OST-A until one PP-dolichol returns."
    )
    chain: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * chain * enzyme,
                 per_cycle=[move(1, chain, engaged), spend(1, enzyme)])
    modify = cycle(rate=transfer * engaged * lipid,
                   per_cycle=[move(1, engaged, product), move(1, lipid, spent), form(1, enzyme)],
                   publish_extent=True)


chain = cell.stock(cytosol, "shh_er_accessible_site", U)
engaged = cell.stock(cytosol, "shh_ost_a", U)
parts: tuple[Component, ...] = (
    HedgehogSite(chain=chain, enzyme=active, engaged=engaged, lipid=donor, spent=carrier, product=precursor),
)
start: dict[Stock, Quantity] = {chain: 0 * U, engaged: 0 * U}
