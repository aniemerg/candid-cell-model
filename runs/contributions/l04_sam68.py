"""R-HSA-8848939. PMID 10913193 supports nuclear PTK6:Sam68
association and reduced RNA binding following tyrosine phosphorylation.
Resolve docking here. Assume temporary exclusion of committed RNA
during docking. PMID 12478298 supports signal-responsive CD44 v5
selection via Sam68. Treat the optional nuclear KHDRBS1 input as
already competent for this event under permissive ERK signaling.
The PTK6 competition on this target is an illustrative hypothesis.
The adhesion-associated kinase pool is separate.

Compare matched precursor and Sam68 pulses with and without nuclear
PTK6 for v5 inclusion and transient TAP availability. Count docked
in both protein inventories and RNA-bound in Sam68 and RNA totals.
Export both forms once. No attribution of downstream protein function.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_srrm4 as splice, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Cd44Choice(splice.NeuralChoice):
    source = "Match FGFR2 assumed 1 T unit-factor capture, 1 T resolution or 1 T skipping."


kinase, sam68, docked, precursor, bound, included, skipped = (
    cell.stock(nucleus, name, U) for name in (
        "nuclear_active_ptk6", "competent_sam68", "ptk6_sam68", "cd44_precursor",
        "sam68_cd44", "cd44_v5_included", "cd44_v5_skipped",
    )
)
targets = {
    name: (rna, cell.stock(nucleus, "tap_cd44_" + name, U),
           cell.stock(cytosol, "cd44_message_" + name, U),
           cell.stock(cytosol, "cd44_inactive_" + name, U))
    for name, rna in (("v5", included), ("skip", skipped))
}
parts: tuple[Component, ...] = (
    synthesis(kinase, 0 * U / T, source="Optional nuclear kinase pulse."),
    degradation(kinase, 0.1 / T, source="Assume free lifetime of 10 T."),
    Access(pool=kinase).named("nuclear_ptk6_access"),
    Access(pool=sam68).named("sam68_access"),
    Access(pool=precursor).named("cd44_splice_access"),
    # Borrow 2/(U T) docking and 0.5/T release from reversible cap partners.
    CapPartner(cap=sam68, partner=kinase, occupied=docked).named("ptk6_sam68_bind"),
    Cd44Choice(precursor=precursor, factor=sam68, bound=bound, included=included, skipped=skipped),
    *(part for name, (rna, loaded, message, inactive) in targets.items() for part in (
        splice.export.HostDelivery(nuclear=rna, receptor=splice.export.tap.pair, loaded=loaded,
                                   message=message).named("cd44_export_" + name),
        tr.MessageDecay(message=message, inactive=inactive).named("cd44_decay_" + name),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (kinase, sam68, docked, precursor, bound)}
start.update({s: 0 * U for pools in targets.values() for s in pools})
