"""PMID 20620871, mouse embryonic neuronal RNA binding and exon
junction data. Transfer repression of tandem DAB1 exons 7b and 7c
to an optional human cortical pulse. Use the existing shared NOVA
pool in a NOVA2-dominant context. Exclude coincident HuD:NOVA1
supply when comparing NOVA2 specifically. Resolve both or neither
exon and treat their joint omission as the existing mobile adaptor.
Keep the 7bc product separate without assigning receptor activity.

At matched DAB1 precursor and occupied Reelin receptors vary NOVA
for CRK recruitment. Count one regulatory factor per commitment,
one transcript through TAP and one chain per completed ribosome.
Hold both templates stable over the short translation interval.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_cd44_v10 as choice, l06_agrn as agrn, l01_dab1 as reelin, translation as tr
from runs.nuclear_inventory import cell, nucleus
from runs.expression_inventory import cytosol


class DabChoice(choice.V10Repression):
    source = "Borrow 1 T unit capture and 1 T resolution, giving equal outcomes at unit NOVA."


precursor, bound, included, skipped, a, b = nuclear = tuple(
    cell.stock(nucleus, "dab1_" + key, U) for key in (
        "precursor", "nova2_bound", "plus_7bc", "minus_7bc", "tap_plus_7bc", "tap_minus_7bc",
    )
)
first, second, ra, rb, longer = cyt = tuple(
    cell.stock(cytosol, "dab1_" + key, U) for key in (
        "7bc_message", "canonical_message", "7bc_ribosomes", "canonical_ribosomes", "7bc_protein",
    )
)
parts: tuple[Component, ...] = (
    choice.Access(pool=precursor).named("dab1_nova_access"),
    DabChoice(precursor=precursor, factor=agrn.nova, bound=bound, included=included, skipped=skipped),
    *(step for label, iso, cargo, message, busy, product in (
        ("7bc", included, a, first, ra, longer), ("canonical", skipped, b, second, rb, reelin.dab),
    ) for step in (
        choice.export.HostDelivery(nuclear=iso, receptor=choice.export.tap.pair,
                                   loaded=cargo, message=message).named("dab1_export_" + label),
        tr.Translation(message=message, free=tr.free, engaged=busy, product=product).named("dab1_translation_" + label),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
