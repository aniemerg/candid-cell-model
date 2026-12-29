"""PMID 12836255, HOXD3 promotes JAGGED1 expression in human cell
lines. Test transfer to a cis-inhibitory hematopoietic context
(PMC10882055, mouse embryonic cells). Keep opposing JAG1 fixed.
Compare ADAM10 stub production across HOXD3 pulses at 0.001 U
responsive sites. Each cis pair holds one locally translated JAG1
and one surface NOTCH1. No transfer to the opposing cell.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_jag1 import surface
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l04_hoxd3 import protein, reporter, tr, export
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class JaggedResponse(reporter.MNTTemplate):
    source = (
        "Use HOXD3-responsive occupancy as an effective regulatory "
        "state with intermediate factors implicit, no direct DNA binding "
        "inferred. Borrow ITGA5 reporter Pol II weights and TAP export. "
        "Include ER insertion in translation. Assume stable surface ligand "
        "and permissive processing during the initial contact pulse."
    )


class JaggedOccupancy(SkaPairing):
    source = "Assume 1/(U T) encounter and 2 T residence for either regulatory or cis contact."


site, occupied, nuclear, tap = (cell.stock(nucleus, "jag1_" + name, U)
                               for name in ("responsive", "hoxd3", "rna", "tap"))
message, retired, busy, er, loaded, outbound, golgi, local, held = states = tuple(
    cell.stock(cytosol, "jag1_" + name, U) for name in (
        "mrna", "inactive_mrna", "ribosomes", "er", "copii", "outbound", "golgi", "local", "cis_notch1",
    )
)
parts: tuple[Component, ...] = (
    JaggedOccupancy(first=site, second=protein, pair=occupied).named("jag1_hoxd3_response"),
    JaggedResponse(productive=reporter.ac.productive, actb=reporter.tx.actb_available,
                   aldh2=reporter.tx.aldh2_available, available=occupied, message=nuclear),
    export.HostDelivery(nuclear=nuclear, receptor=export.tap.pair, loaded=tap, message=message).named("jag1_rna_export"),
    tr.MessageDecay(message=message, inactive=retired).named("jag1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=er).named("translate_jag1"),
    Budding(cargo=er, capacity=coat, loaded=loaded, outbound=outbound, arrived=golgi).named("jag1_budding"),
    SurfaceDelivery(arrived=golgi, exposed=local).named("local_jag1_delivery"),
    JaggedOccupancy(first=local, second=surface, pair=held).named("jag1_cis"),
    # Local JAG1 has a second draw from the trans contact with opposing
    # NOTCH2 in l09_jag1_notch2_trans, so its one policy is published here.
    Access(pool=local).named("local_jag1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, occupied, nuclear, tap, *states)}
