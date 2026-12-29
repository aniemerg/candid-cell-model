"""A Rab3A vesicle can lose GTP before productive docking.

Rabphilin binding temporarily shields the active switch from Rab3GAP.
Include protected vesicles in both Rab3A and dense-core inventories.
Premature intrinsic reset regenerates a mobile vesicle, Rab3A-GDP and
phosphate. Retrying then consumes additional GTP via l11_rab3gap1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rab3gap1 import recruited, inactive, mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Rab3aResidence(Component):
    source = (
        "P20336 RHEA:19669, PMID 2501306 intrinsic GTPase, PMID "
        "10859313 rabphilin inhibition of Rab3-GAP on Rab3A in vitro. "
        "Assume one reversible effector per switch and complete protection "
        "while occupied. Test the limiting case where spontaneous reset "
        "before docking returns cargo to the mobile pool. Choose intrinsic "
        "hazard 5% of the unit GAP dilute hazard. Borrow CADPS2 encounter "
        "and release scales with 2/T access as for other Rab cohorts. "
        "Water and H+ buffered, protein totals fixed during the pulse."
    )
    loaded: Stock = reads_amount(U)
    rabphilin: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    vesicle: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    intrinsic = parameter(0.05 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(loaded, capacity=limit * loaded, grant=proportional)
    bind = cycle(rate=capture * rabphilin * loaded,
                 per_cycle=[move(1, loaded, held), spend(1, rabphilin)])
    leave = cycle(rate=release * held, per_cycle=[move(1, held, loaded), form(1, rabphilin)])
    reset = cycle(rate=intrinsic * loaded,
                  per_cycle=[move(1, loaded, vesicle), form(1, free), form(1, pi)], publish_extent=True)


rabphilin = cell.stock(cytosol, "available_rph3a", U)
held = cell.stock(cytosol, "dense_core_rab3a_gtp_rph3a", U)
route = Rab3aResidence(loaded=recruited, rabphilin=rabphilin, held=held,
                       free=inactive, vesicle=mobile, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {rabphilin: 0 * U, held: 0 * U}
