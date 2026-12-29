"""R-HSA-9759496, PMIDs 10320525 and 8163513. Route the entire
promoter-dependent CDH11 output through a nascent intermediate once.
Leave direct mature pulses untouched. Assume one representative
major-intron commitment per message. Omit other introns,
buffer early recognition and count one U2 per committed RNA and
one receptor pair per loaded RNA until respective releases.

Compare 0.1 and 1 U U2 at matched active promoter for canonical RNA
delivered to miR-200c and for U2 competition with ACTB. Sum nascent,
engaged, processed, loaded and existing cytosolic message states.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, reads_amount, reads_flow, spend
from runs.contributions import l04_adar2 as export, l04_u2af as splice, l07_cdh11 as gene
from runs.contributions.l05_cdh11v import message as variant_message
from runs.nuclear_inventory import cell, nucleus


class CanonicalSplice(Component):
    source = "Assume unit partner capture in 1 T and 1 T processing including U2 return."
    direct: Flow = reads_flow(U / T)
    incoming: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    intron: Stock = reads_amount(U)
    variant: Stock = reads_amount(U)
    # R-HSA-9759502. PMID 10320525 reports variant RNA in normal
    # human tissues. Assume a 10% variant choice for a permissive
    # cohort, not an inferred tissue ratio. Share the representative
    # U2 dwell and count one excised equivalent of unspecified length
    # per outcome. Compare fractions 0 and 0.1 for competition at
    # miR-200c and the ribosome pool with identical total splice flux.
    variant_fraction = parameter(0.1, within=(0, 1))
    assembly = parameter(1 / (U * T), nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    redirect = control(target=direct, replace=0 * direct.baseline)
    recruit = cycle(
        rate=assembly * particle * incoming,
        per_cycle=[spend(1, particle), spend(1, incoming), form(1, engaged)],
    )
    splice = cycle(
        rate=(1 - variant_fraction) * processing * engaged,
        per_cycle=[spend(1, engaged), form(1, particle), form(1, mature), form(1, intron)],
        publish_extent=True,
    )


    alternative = cycle(
        rate=variant_fraction * processing * engaged,
        per_cycle=[spend(1, engaged), form(1, particle), form(1, variant), form(1, intron)],
        publish_extent=True,
    )


variant = cell.stock(nucleus, "cdh11_variant_processed", U)
variant_loaded = cell.stock(nucleus, "tap_cdh11_variant", U)
nascent = cell.stock(nucleus, "cdh11_nascent", U)
engaged = cell.stock(nucleus, "cdh11_committed_u2", U)
mature = cell.stock(nucleus, "cdh11_canonical_processed", U)
intron = cell.stock(nucleus, "cdh11_excised", U)
loaded = cell.stock(nucleus, "tap_cdh11_canonical", U)
parts: tuple[Component, ...] = (
    gene.CadherinMessage(productive=gene.ac.productive, actb=gene.tx.actb_available,
                         aldh2=gene.tx.aldh2_available, available=gene.bound,
                         message=nascent).named("cdh11_primary_output"),
    CanonicalSplice(direct=gene.output.transcribe, incoming=nascent, particle=splice.free_u2,
                    engaged=engaged, mature=mature, intron=intron, variant=variant),
    splice.FactorAccess(available=engaged).named("cdh11_choice_access"),
    export.HostDelivery(nuclear=variant, receptor=export.tap.pair, loaded=variant_loaded,
                        message=variant_message).named("cdh11_variant_export"),
    export.HostDelivery(nuclear=mature, receptor=export.tap.pair, loaded=loaded,
                        message=gene.message).named("cdh11_canonical_export"),
)
start: dict[Stock, Quantity] = {
    variant: 0 * U, variant_loaded: 0 * U,
    nascent: 0 * U, engaged: 0 * U, mature: 0 * U, intron: 0 * U, loaded: 0 * U,
}
