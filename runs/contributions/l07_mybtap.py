"""TAp73 to MYB to FOXJ1 in a multiciliated airway precursor.

R-HSA-9961078 and PMIDs 26947080, 27257214 support TAp73 binding
and MYB activation. PMID 24048590 places MYB upstream of Foxj1
in developing mouse airways. Borrow the direction for an effective
early response without claiming direct human MYB contact. Use only
FOXJ1 capacity left by TAp73 and GMNC. MYB is retained during output.

With limiting TAp73 compare absent and 0.001 U MYB promoter. Early
MYB recruitment competes with direct FOXJ1 activation. Translated
MYB can later support FOXJ1 and DNAI1 as direct occupancy falls.
Count four TAp73 chains in bound. Vacant plus bound is the MYB
locus total. At most 0.001 U weight remains available for FOXJ1
across all routes. Assume rapid export and nuclear delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l07_foxj1 as f, l07_tap73 as p, l07_tap73_foxj1 as direct
from runs.contributions import transcription as tx, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class MybResponse(f.AirwayOutput):
    source = "PMID 24048590. Assume a saturating response with midpoint 0.001 U, one promoter scale."
    myb: Stock = reads_amount(U)
    half = parameter(0.001 * U, within=(0.000001, 100))
    transcribe = flow(
        source=external("implicit_nucleotides"), target=f.AirwayOutput.message,
        rate=ac.elongation.turnover * f.AirwayOutput.productive * f.AirwayOutput.available
        / (f.AirwayOutput.actb + f.AirwayOutput.aldh2 + 1 * U) * myb / (myb + half),
        publish_total=True,
    )


site = cell.stock(nucleus, "myb_promoter", U)
bound = cell.stock(nucleus, "myb_promoter_tap73", U)
myb = cell.stock(nucleus, "active_myb", U)
message = cell.stock(cytosol, "myb_mrna", U)
inactive = cell.stock(cytosol, "inactive_myb_mrna", U)
engaged = cell.stock(cytosol, "myb_ribosomes", U)
parts: tuple[Component, ...] = (
    f.AirwayDock(free=p.four, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed).named("myb_dock"),
    f.AirwayOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=bound, message=message).named("myb_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("myb_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=myb).named("translate_myb"),
    degradation(myb, 0.25 / T, source="Assume transient early MYB with 4 T mean residence."),
    MybResponse(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=direct.dock.vacant, message=direct.output.message, myb=myb),
)
start: dict[Stock, Quantity] = {x: 0 * U for x in (site, bound, myb, message, inactive, engaged)}
