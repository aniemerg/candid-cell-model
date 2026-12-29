"""Partition accessible ACTB polymer between nexilin splice forms.

Q0ZGT2, PMID 15823560 supports human F-actin association. Transfer
two versus one filament contacts from rat b- and s-nexilin
(PMC2133087) as a splice-form hypothesis. Assume the second contact
of long nexilin encounters another filament at a junction, without
inferring geometry or force. Count each contacted segment as one
inaccessible polymer equivalent, with no new growth or hydrolysis.

Exchange long for short at equal total nexilin. Compare available
polymer for talin engagement. Add one ACTB per single and two per
bridge to the existing polymer balance. Each complex retains only
one nexilin of its originating form.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.destinations import filament
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NexilinContact(TransContact):
    source = (
        "Reuse reversible 1:1 encounter arithmetic at 1/(U T) with "
        "2 T mean residence. Equal rates isolate binding valence."
    )


long, short, single, bridge, attached = states = tuple(
    cell.stock(cytosol, "nexn_" + label, U)
    for label in ("long", "short", "long_one_actb", "long_two_actb", "short_one_actb")
)
parts: tuple[Component, ...] = (
    Access(pool=single).named("nexn_single_access"),
    NexilinContact(receptor=long, sites=filament, occupied=single).named("long_nexn_first"),
    NexilinContact(receptor=single, sites=filament, occupied=bridge).named("long_nexn_second"),
    NexilinContact(receptor=short, sites=filament, occupied=attached).named("short_nexn"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
