"""Reactome R-HSA-9766219 black box, epithelial E-cadherin CDH1.

PMID 16980628 identifies MDM2 binding and ubiquitylation in human
cell lines. Resolve the reversible interaction here. Only mobile
CDH1:CTNNB1 pairs are accessible by assumption, retaining beta-catenin.
A binding experiment can compare p120 retention and ADAM10 cleavage
at matched surface delivery. Binding itself neither tags nor destroys
the cadherin. Include the complex in all three protein balances.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ank3 import pair
from runs.contributions.l09_arf import mdm
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadherinDocking(Component):
    source = (
        "Assume a shuttling intact MDM2 fraction. Keep the existing short "
        "pulse of nuclear MDM2 and its cleavage and SUMO routes. Set "
        "export to zero outside the epithelial comparison, with 1/T "
        "return as in SCF exchange. Use the l01_p120 docking scale and "
        "a two-T reversible residence. No measured Kd assumed."
    )
    nuclear: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    cadherin: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    export = parameter(0 / T, nonnegative=True)
    reentry = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    outward = flow(source=nuclear, target=mobile, rate=export * nuclear)
    inward = flow(source=mobile, target=nuclear, rate=reentry * mobile)
    bind = cycle(rate=capture * mobile * cadherin,
                 per_cycle=[spend(1, mobile), move(1, cadherin, complexed)], publish_extent=True)
    detach = cycle(rate=release * complexed,
                   per_cycle=[form(1, mobile), move(1, complexed, cadherin)])


mobile = cell.stock(cytosol, "available_mdm2", U)
bound = cell.stock(cytosol, "surface_mdm2_cdh1_ctnnb1", U)
route = CadherinDocking(nuclear=mdm, mobile=mobile, cadherin=pair, complexed=bound)
parts: tuple[Component, ...] = (route, Access(pool=mobile).named("mobile_mdm2_access"))
# Compare export = 1/T against zero with a positive surface pair pulse.
start: dict[Stock, Quantity] = {mobile: 0 * U, bound: 0 * U}
