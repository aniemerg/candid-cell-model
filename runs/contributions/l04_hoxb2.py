"""R-HSA-5617485. Mouse hindbrain reporters and DNA binding
in PMC84356 support ternary Hoxb1, Pbx and Meis occupancy.
Transfer to a conditional human HOXB2 enhancer. Use the existing
PBX1:MEIS2 pool as family representatives. Count an effective DNA
opportunity, then retain all partners through repeated output. Use
a small reporter-like Pol II completion weight (e.g. 0.01 U sites).
Processing and nuclear import of protein are implicit.

Compare matched HOXB1 and TALE inputs with and without HOXA3 for
available PBX1:MEIS2 and HOXB2 ribosome use. Each occupied site
holds one of each factor. One TAP pair returns per delivered message
and one ribosome per new HOXB2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_hoxb1 as b1, l04_hoxa3 as a3, l04_adar2 as export
from runs.contributions import l04_mnt as reporter, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Hoxb2Binding(Component):
    source = "Match HOXB1 1 T unit-partner capture and 2 T residence."
    pair: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * pair * factor * site,
                 per_cycle=[move(1, site, bound), spend(1, pair), spend(1, factor)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, site), form(1, pair), form(1, factor)])


class Hoxb2Template(reporter.MNTTemplate):
    source = "Borrow MNT completion weight with only occupied sites competent."


site, bound, nuclear, loaded, protein = (
    cell.stock(nucleus, name, U) for name in (
        "hoxb2_enhancer", "hoxb2_hoxb1_pbx1_meis2", "hoxb2_nuclear_message", "tap_hoxb2", "available_hoxb2",
    )
)
message, inactive, engaged = (
    cell.stock(cytosol, name, U) for name in ("hoxb2_message", "hoxb2_inactive", "hoxb2_ribosomes")
)
parts: tuple[Component, ...] = (
    Hoxb2Binding(pair=a3.pair, factor=b1.free, site=site, bound=bound),
    Hoxb2Template(productive=reporter.ac.productive, actb=reporter.tx.actb_available,
                  aldh2=reporter.tx.aldh2_available, available=bound, message=nuclear),
    export.HostDelivery(nuclear=nuclear, receptor=export.tap.pair, loaded=loaded,
                        message=message).named("hoxb2_export"),
    tr.MessageDecay(message=message, inactive=inactive).named("hoxb2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_hoxb2"),
    degradation(protein, 0.05 / T, source="Borrow 20 T HOXB1 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (
    site, bound, nuclear, loaded, protein, message, inactive, engaged,
)}
