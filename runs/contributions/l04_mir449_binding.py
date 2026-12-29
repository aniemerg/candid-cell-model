"""Replace the direct miR-449 silencing flux with a bound intermediate.

R-HSA-9960301 and PMID 21602795, human airway epithelial NOTCH1
repression. Retain l05_mir449 as owner of guide loading, retirement,
message supply scenario and translation. Use its existing repression
coefficient to preserve the low-occupancy quasi-steady flux: at 1/T
release and 0.25/T inactivation, one fifth of captures retire an RNA.
Multiply the original encounter coefficient by five and disable the
lumped exit so the same message cannot be retired twice.

At equal positive NOTCH1 and miR-449 pulses compare with and without
miR-34. Follow ribosome loading and APH1A input. Count each complex
as one message and one loaded AGO2. Both dissociation and inactivation
return miR-449 RISC. No extra guide loading, cleavage or synthesis.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, proportional, reads_amount, reads_flow, share, spend
from runs.contributions import l05_mir449 as notch
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Notch449Binding(Component):
    source = (
        "R-HSA-9960301. Borrow miR-34 release and inactivation hazards "
        "and 3/T mobilization cap for guide retirement vs target capture."
    )
    direct: Flow = reads_flow(U / T)
    loaded: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    repression = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(loaded, capacity=ceiling * loaded, grant=proportional)
    resolution = share(bound, capacity=ceiling * bound, grant=proportional)
    replace_lumped = control(target=direct, replace=0 * direct.baseline)
    capture = cycle(
        rate=5 * notch.silencing.repression * loaded * message,
        per_cycle=[spend(1, loaded), spend(1, message), form(1, bound)],
        publish_extent=True,
    )
    dissociate = cycle(rate=release * bound,
                       per_cycle=[spend(1, bound), form(1, message), form(1, loaded)])
    retire = cycle(rate=repression * bound,
                   per_cycle=[spend(1, bound), form(1, inactive), form(1, loaded)],
                   publish_extent=True)


bound = cell.stock(cytosol, "notch1_mir449_ago2", U)
route = Notch449Binding(direct=notch.silencing.silence, loaded=notch.loaded, bound=bound,
                        message=notch.message, inactive=notch.inactive)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {bound: 0 * U}
