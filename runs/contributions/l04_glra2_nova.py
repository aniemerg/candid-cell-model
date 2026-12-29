"""PMID 10719891. Mouse neuronal RNA and reporter data support
NOVA1 promotion of GLRA2 exon 3A. Assume this direction holds for
a human neuronal precursor limited to mutually exclusive 3A or 3B.
Use the NOVA1-accessible fraction of the AGRN pool. Both products
supply the shared alpha2 allotment. No isoform-specific gating
or difference in ER handling inferred.

At equal AGRN and HuD-supported NOVA1 inputs vary GLRA2 precursor
for AGRN Z inclusion and alpha2 supply. Count one NOVA per bound
precursor and one RNA across splice outcomes and TAP delivery.
Each engaged chain ties up one SEC61 site and ribosome. Count four
alpha2 per assembled receptor. Assume stable templates and chains.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_srrm4 as splice, l06_agrn as agrn, l08_glrb as gly
from runs.contributions.l06_secretory import LuminalTransit
from runs.nuclear_inventory import cell, nucleus
from runs.expression_inventory import cytosol


class AlphaChoice(splice.NeuralChoice):
    source = "Borrow 1 T unit capture and resolution. Included denotes 3A and skipped denotes 3B."


class AlphaInsertion(LuminalTransit):
    source = "Assume 1 T unit initiation and 1 T insertion like AGRN. Pool folding into completion."


precursor, held, a, b, first, second = nuclear = tuple(
    cell.stock(nucleus, "glra2_" + name, U)
    for name in ("precursor", "nova_bound", "ex3a", "ex3b", "tap_3a", "tap_3b")
)
ma, mb, ra, rb = cyt = tuple(
    cell.stock(cytosol, "glra2_" + name, U)
    for name in ("message_3a", "message_3b", "sec61_3a", "sec61_3b")
)
parts: tuple[Component, ...] = (
    splice.Access(pool=agrn.nova).named("nova_glra2_access"),
    splice.Access(pool=precursor).named("glra2_choice_access"),
    AlphaChoice(precursor=precursor, factor=agrn.nova, bound=held, included=a, skipped=b),
    *(component for label, iso, loaded, message, busy in (
        ("3a", a, first, ma, ra), ("3b", b, second, mb, rb),
    ) for component in (
        splice.export.HostDelivery(nuclear=iso, receptor=splice.export.tap.pair,
                                   loaded=loaded, message=message).named("glra2_export_" + label),
        AlphaInsertion(template=message, channel=agrn.site, ribosome=agrn.free,
                       complex_=busy, lumen=gly.alpha).named("glra2_insert_" + label),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
