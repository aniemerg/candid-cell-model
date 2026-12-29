"""Add soluble VAMP2 and SGTA instead of a preformed client pulse.

Compare TRC40 insertion with or without SGTA. Add soluble to the
l11_bag6 VAMP2 balance. Free SGTA plus client plus bridge is conserved
as TRC40 handoff returns the chaperone for capture of a second client.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_bag6 import sgta, client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SgtaCapture(Component):
    source = (
        "R-HSA-9609921. Shao et al., Science 2017 Fig 3 reconstituted "
        "TA binding sampled at 2 s, SGTA release half-time about 12 s. "
        "Borrow fast capture relative to release for VAMP2, assuming "
        "unit-input 0.5 T capture and 3 T dissociation half-time. No "
        "seconds calibration. Use one stable SGTA dimer equivalent per "
        "chain and budget 2/T for dissociation plus BAG6 encounters."
    )
    soluble: Stock = reads_amount(U)
    sgta: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    release = parameter((0.693 / 3) / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(client, capacity=ceiling * client, grant=proportional)
    capture = cycle(rate=binding * soluble * sgta,
                    per_cycle=[move(1, soluble, client), spend(1, sgta)], publish_extent=True)
    dissociate = cycle(rate=release * client,
                       per_cycle=[move(1, client, soluble), form(1, sgta)])


soluble = cell.stock(cytosol, "newly_available_vamp2", U)
route = SgtaCapture(soluble=soluble, sgta=sgta, client=client)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {soluble: 0 * U}
