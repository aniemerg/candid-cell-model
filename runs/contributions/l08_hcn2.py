"""Q9UL51. PMC2233656 inside-out patch coexpression of HCN1
and HCN2, maximum voltage shift 14 mV, half response 0.19 µM,
Hill coefficient 1.3. Map 1 µM/U as for PDE4A and approximate
the response slope by one. Supply a distinct mixed 2:2 cohort,
without inferring native stoichiometry or counting HCN1 homomers
as available subunits.

Vary PDE4D activity at equal cyclic AMP input and follow Na/K pump
demand. Conserve channels, Na and K separately. Assume rapid cAMP
binding to sparse sites with negligible ligand depletion.
"""
from cellmodel import Component, Quantity, Stock, U, flow, parameter, reads_amount
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l08_hcn1 import HcnOne
from runs.contributions.l10_nak import sodium_in, sodium_out, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MixedHcn(HcnOne):
    source = (
        "Borrow HCN1 fixed hyperpolarization, closing and independent "
        "Na and K passage. Represent the positive activation shift as "
        "a saturable twofold opening gain at that voltage. The gain "
        "is assumed, not converted from the measured voltage shift."
    )
    signal: Stock = reads_amount(U)
    half = parameter(0.19 * U, within=(0.001, 1000))
    gate = flow(source=HcnOne.closed, target=HcnOne.opened,
                rate=HcnOne.opening * HcnOne.closed * (1 + signal / (half + signal)))


closed = cell.stock(cytosol, "mixed_hcn1_hcn2_closed", U)
opened = cell.stock(cytosol, "mixed_hcn1_hcn2_open", U)
route = MixedHcn(closed=closed, opened=opened, signal=camp, no=sodium_out,
                 ni=sodium_in, ko=potassium_out, ki=potassium_in)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {closed: 0 * U, opened: 0 * U}
