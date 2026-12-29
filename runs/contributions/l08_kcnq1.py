"""P51787 RHEA:29463. Optional cardiac KCNQ1-KCNE1 slow rectifier.
doi:10.1038/s41422-025-01182-9 supports dual PIP2 binding in gating.
Select preassembled channels with four KCNQ1, four KCNE1 and permissive
bound calmodulin. This is a fixed composition scenario. Approximate
the lipid requirement by two independent effective occupancies per
channel without material sequestration in this sparse cohort.

Compare potassium recovery by the Na/K pump under equal depolarizing
drive with and without PLC-mediated PIP2 consumption. Each net efflux
moves one K into the bath. Count four KCNQ1 per closed or open complex.
Short stable pulse neglects new delivery and loss.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SlowRectifier(Component):
    source = (
        "Assume fixed outward drive, 1 U lipid half occupancy as for "
        "GIRK2, and 1/T maximum opening slower than Kv1.4. Choose 1 T "
        "open residence and match Kv1.5 permeability. Omit reversal."
    )
    resting: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    activation = parameter(1 / T, nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _occupancy = lipid / (1 * U + lipid)
    gate = flow(source=resting, target=conducting, rate=activation * resting * _occupancy * _occupancy)
    shut = flow(source=conducting, target=resting, rate=closure * conducting)
    efflux = flow(source=inside, target=outside, rate=permeability * conducting * inside,
                  publish_total=True)


closed = cell.stock(cytosol, "surface_kcnq1_kcne1_closed", U)
opened = cell.stock(cytosol, "surface_kcnq1_kcne1_open", U)
route = SlowRectifier(resting=closed, conducting=opened, lipid=pip2,
                      inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {closed: 0 * U, opened: 0 * U}
