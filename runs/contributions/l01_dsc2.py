"""Added surface DSC2 competes indirectly with periplakin for keratin.

Use the external calcium aliquot as a local permissive signal. Trace
junctional binding is assumed negligible for bath depletion. Each captured
plaque holds one DSC2 unit and one of the shared keratin contacts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_pkd1l3 import bath
from runs.contributions.l12_ppl import accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DesmosomalCapture(Component):
    source = (
        "Q02487 row 891087 IBA. PMC4021477 Fig 1 Dsc2a-dependent "
        "desmoplakin recruitment, PMC4932976 cadherin binding. Assume "
        "abundant opposing desmoglein, plakoglobin and desmoplakin. "
        "Collapse them into a calcium-sensitive competent junction. "
        "Linear bath dependence in the low occupancy range. Borrow "
        "l12_ppl capture and release scales, assuming adhesion decays "
        "after keratin release. No imposed intracellular calcium trigger."
    )
    calcium: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    plaque: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    formation = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.4 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(contact, capacity=ceiling * contact, grant=proportional)
    choice_limit = share(plaque, capacity=ceiling * plaque, grant=proportional)
    dock = flow(source=mobile, target=plaque, rate=formation * calcium * mobile)
    leave = flow(source=plaque, target=mobile, rate=release * plaque)
    tether = cycle(rate=capture * plaque * contact,
                   per_cycle=[spend(1, plaque), spend(1, contact), form(1, attached)])
    detach = cycle(rate=release * attached,
                   per_cycle=[spend(1, attached), form(1, contact), form(1, plaque)])


mobile = cell.stock(cytosol, "surface_dsc2", U)
plaque = cell.stock(cytosol, "dsc2_adhesive_plaque", U)
attached = cell.stock(cytosol, "dsc2_keratin_link", U)
junction = DesmosomalCapture(calcium=bath, mobile=mobile, plaque=plaque,
                             contact=accessible, attached=attached)
parts: tuple[Component, ...] = (junction,)
start: dict[Stock, Quantity] = {mobile: 0 * U, plaque: 0 * U, attached: 0 * U}
