"""AP4 partitions between APP and ATG9A at the TGN.

Vary RUSC2 with fixed TGN ATG9A input and compare peripheral ATG9A,
assembly-site progression and kinesin demand. One loaded unit holds
a carrier, RUSC2 and kinesin. Return the coat before motor transit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l01_htt as transport
from runs.contributions.l09_ap4_app import local, free
from runs.contributions.l11_snx30 import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AtgCarrier(Component):
    source = (
        "Q8N2Y8 PMID 30262884 AP4-dependent ATG9A traffic. Assume "
        "one TGN cargo unit per ARF1-localized AP4. Borrow APP "
        "capture at 1/(U T) and 1 T transit to an uncoated carrier "
        "with retained sorting identity. Separate from endosomal input."
    )
    adaptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * adaptor * cargo, per_cycle=[move(1, cargo, selected), spend(1, adaptor)])
    bud = cycle(rate=release * selected, per_cycle=[move(1, selected, carrier), form(1, free)])


class RuscTransport(transport.ReceptorTransport):
    source = (
        "PMC8693955 human cell KIF5B-dependent peripheral distribution. "
        "Assign shared kinesin-1 to compatible KIF5B motors. Assume "
        "permissive WDR47, 0.5/(U² T) selection, 1 U microtubule "
        "midpoint and one ATP per trip as for BDNF transport."
    )


tgn, selected, carrier, rusc, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "tgn_atg9a", "ap4_atg9a", "post_ap4_atg9a", "available_rusc2", "rusc2_kinesin_atg9a"))
parts: tuple[Component, ...] = (
    AtgCarrier(adaptor=local, cargo=tgn, selected=selected, carrier=carrier, free=free),
    RuscTransport(cargo=carrier, motor=transport.mobile, adaptor=rusc, track=transport.polymer,
                  loaded=loaded, arrived=mobile, atp=transport.atp_c, adp=transport.adp_c, pi=transport.phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
