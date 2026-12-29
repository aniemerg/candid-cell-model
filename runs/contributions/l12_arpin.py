"""Q7Z6K5. PMID 24132237 supports Rac-dependent recruitment and
activation of Arpin. doi:10.1038/s41467-022-28112-2 supports one
inhibitor at the Arp3 site. Treat active RAC1 as a localization cue
without direct sequestration. Assume capture before side binding only,
leaving existing branches intact.

Compare daughter ACTB incorporation after matched RAC1 pulses with
different Arpin. Count one intact Arp2/3 and one Arpin in inhibited.
Complex release restores both. No call on the ACTB monomer inventory.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_arp import free
from runs.contributions.l11_armus import rac
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EdgeInhibition(Component):
    source = __doc__
    rac: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    arp: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    # Assume 1 T recruitment at unit RAC1, 2 T edge residence.
    # Match competing side binding and escape in l01_arp. No
    # conversion of solution affinities into local amount units.
    limit = parameter(2 / T, nonnegative=True)
    access = share(local, capacity=limit * local, grant=proportional)
    recruit = parameter(1 / (U * T), nonnegative=True)
    leave = parameter(0.5 / T, nonnegative=True)
    capture = parameter(0.7 / (U * T), nonnegative=True)
    escape = parameter(0.3 / T, nonnegative=True)
    arrive = flow(source=available, target=local, rate=recruit * rac * available)
    return_free = flow(source=local, target=available, rate=leave * local)
    block = cycle(rate=capture * local * arp,
                  per_cycle=[move(1, arp, inhibited), spend(1, local)], publish_extent=True)
    release = cycle(rate=escape * inhibited,
                    per_cycle=[move(1, inhibited, arp), form(1, local)])


available = cell.stock(cytosol, "available_arpin", U)
local = cell.stock(cytosol, "edge_arpin", U)
inhibited = cell.stock(cytosol, "arpin_arp2_3", U)
parts: tuple[Component, ...] = (
    EdgeInhibition(rac=rac, available=available, local=local, arp=free, inhibited=inhibited),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (available, local, inhibited)}
