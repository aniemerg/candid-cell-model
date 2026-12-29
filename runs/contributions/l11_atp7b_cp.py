"""Follow an optional hepatic CP cohort through secretion to iron oxidation.

With equal translated precursor and extracellular Fe(II) pulses compare
delivery with and without Cu-ATOX1. Include six Cu per loaded, secreted
or cleared chain in the delivery balance. Keep GPI-CP supply separate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_atox import delivered
from runs.contributions.l05_cp import ferric, ferrous, oxygen
from runs.contributions.l06_cp_loop import precursor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SolubleCP(Component):
    source = (
        "PMID 21518405 hepatocyte copper incorporation and secretion, "
        "PMID 10550686 human plasma CP six integral Cu. Assume the "
        "translated cohort is soluble isoform and has reached late "
        "secretory compartments. Lump metal insertion into one event "
        "linear in ATP7B-delivered Cu, one Cu per T at unit inputs. "
        "Share precursor with loss up to two pools/T. Assume 1 T mean "
        "secretory delay and 10 T extracellular lifetime. Borrow l05_cp "
        "oxidation scale and RHEA:11148 with buffered protons and water."
    )
    apo: Stock = reads_amount(U)
    cu: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    fe2: Stock = reads_amount(U)
    fe3: Stock = reads_amount(U)
    o2: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(apo, capacity=ceiling * apo, grant=proportional)
    insertion = parameter(1 / (U * T), nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    clearance = parameter(0.1 / T, nonnegative=True)
    oxidation = parameter(0.25 / (U * U * T), nonnegative=True)
    assemble = cycle(
        rate=insertion * apo * cu / 6,
        per_cycle=[move(1, apo, loaded), spend(6, cu)], publish_extent=True,
    )
    release = flow(source=loaded, target=secreted, rate=exit_rate * loaded, publish_total=True)
    remove = flow(source=secreted, target=cleared, rate=clearance * secreted, publish_total=True)
    oxidize = cycle(
        rate=oxidation * secreted * fe2 * o2,
        per_cycle=[move(4, fe2, fe3), spend(1, o2)], publish_extent=True,
    )


loaded = cell.stock(cytosol, "secretory_holo_soluble_cp", U)
secreted = cell.stock(cytosol, "extracellular_soluble_holo_cp", U)
cleared = cell.stock(cytosol, "cleared_soluble_holo_cp", U)
route = SolubleCP(apo=precursor, cu=delivered, loaded=loaded, secreted=secreted,
                  cleared=cleared, fe2=ferrous, fe3=ferric, o2=oxygen)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {loaded: 0 * U, secreted: 0 * U, cleared: 0 * U}
