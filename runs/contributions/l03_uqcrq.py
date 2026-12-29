"""O14949 R-HSA-9866104. One membrane UQCRQ joins UQCRB and
protected MT-CYB to release COMB. Assume rapid inner membrane
insertion after TOM passage. Leave the specific insertase open.
Niu et al PMID 35579278 EV2 Tab3 row 2150 estimates 6.23 million
copies per human hepatocyte across states. It does not identify
the unassembled precursor or calibrate the optional message pulse.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.contributions.l03_uqcc6 import uq
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


def membrane_pulse(name, product):
    """One translated chain per completion and one TOM pore per passage."""
    message, inactive, engaged, precursor, held = states = tuple(
        cell.stock(cytosol, name + "_" + label, U)
        for label in ("mrna", "inactive", "ribosomes", "precursor", "tom_bound")
    )
    return (
        tr.MessageDecay(message=message, inactive=inactive).named(name + "_decay"),
        tr.Translation(message=message, free=tr.free, engaged=engaged,
                       product=precursor).named("translate_" + name),
        TomTransit(pore=free, cargo=precursor, engaged=held,
                   delivered=product).named(name + "_passage"),
    ), {s: 0 * U for s in states}


# At fixed UQCRB and nascent CYB compare limiting versus abundant
# message. Count every completed chain in precursor, pore, free
# inserted UQCRQ or one stabilization event. Later assemblies
# retain UQCRQ. Do not attribute complex III activity to the trio.
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = membrane_pulse("uqcrq", uq)
