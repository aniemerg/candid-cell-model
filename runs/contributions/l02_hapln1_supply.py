"""P10915 PMID 15456769. Select the SOX9-responsive human cartilage
link protein enhancer in a permissive mesenchymal cell. Other enhancers
and cell-specific SOX5 or SOX6 dependence remain implicit. Use one
effective SOX9 contact per template with rapid RNA processing and
export. Withhold airway and neural crest inputs.

Compare ACAN retention on HA and coat demand across nuclear SOX9
at 0.001 U responsive sites. Bound plus vacant counts templates.
Each translating chain holds one SEC61-TRAP and one ribosome, each
loaded link one coat slot. Each stabilized ACAN patch retains one
link with ten HA repeats before existing fragmentation reactions.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l06_secretory as entry, l11_copii as coat, transcription as tx, translation as tr
from runs.contributions.l02_acan import hapln1
from runs.contributions.l05_foxd3_expression import sox9
from runs.contributions.l07_rbpms import ReporterBinding, ReporterOutput
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class LinkTranslation(entry.LuminalTransit):
    source = "Use SEC61 unit delivery with signal removal, folding and glycan processing implicit."


vacant, bound = nuclear = tuple(cell.stock(nucleus, name, U) for name in (
    "hapln1_responsive_site", "hapln1_sox9",
))
message, inactive, busy, er, loaded, outbound, golgi = cyt = tuple(
    cell.stock(cytosol, "hapln1_" + stage, U)
    for stage in ("mrna", "inactive", "sec61", "er", "copii", "outbound", "golgi")
)
parts: tuple[Component, ...] = (
    Access(pool=sox9).named("sox9_nuclear_access"),
    ReporterBinding(free=sox9, vacant=vacant, bound=bound, opened=ac.opened,
                    closed=ac.closed).named("hapln1_recruit"),
    ReporterOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=bound, message=message).named("hapln1_template"),
    tr.MessageDecay(message=message, inactive=inactive).named("hapln1_decay"),
    LinkTranslation(template=message, channel=entry.site, ribosome=entry.free, complex_=busy, lumen=er),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi).named("hapln1_exit"),
    coat.SurfaceDelivery(arrived=golgi, exposed=hapln1).named("hapln1_secretion"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
