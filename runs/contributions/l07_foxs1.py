"""O43638. FOXS1-sensitive FOXO4 input precedes kinase choice.

UniProt O43638 function, promoter repression by similarity. Test
transfer to a permissive human vascular cohort only. Represent net
repression by one exclusive FOXS1 footprint, without claiming a
measured DNA contact or complete FOXO4 dependence on this promoter.
Use 0.001 U of residual locus weight. Assume rapid transcript export.

At equal AKT2 and JNK pulses vary nuclear FOXS1. Count one site and
one repressor per held unit. Each newly made chain is initially
unmodified. Follow competition between YWHAZ capture and nuclear
FOXO4 entry, CAT output and myocardin sequestration. Assume the
new protein cohort is stable over this short signaling interval.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_rala_foxo4 import fox
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class FoxsMask(PromoterBinding):
    source = "Assume 1/(U T) capture and 2 T residence at an accessible FOXO4 site as for ERF."


factor, site, held = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "free_foxs1", "foxo4_promoter", "foxo4_foxs1",
))
message, inactive, busy = cyt = tuple(cell.stock(cytosol, "foxo4_" + key, U)
                                     for key in ("message", "inactive", "ribosomes"))
parts: tuple[Component, ...] = (
    FoxsMask(free=factor, vacant=site, bound=held, opened=ac.opened, closed=ac.closed),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=site, message=message).named("foxo4_template"),
    tr.MessageDecay(message=message, inactive=inactive).named("foxo4_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=fox).named("translate_foxo4"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
