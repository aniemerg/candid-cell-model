"""CORUM 1287 and PMID 9858532. Human WERI-1 nuclear extracts
support hnRNP H and F association in neuronal c-src N1 splicing.
Represent a supplied responsive neuronal precursor, with other enhancer
components permissive. Assume one exchangeable H:F pair per inclusion
commitment, without inferring that this is the sole active stoichiometry.

Vary F at matched H and SRC precursor and follow relative N1 export
and free TAP. Count H both in free pairs and on committed precursor,
in addition to free and INSR-associated H. Both products use ordinary
message turnover. No differential protein activity assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_hnrnph1 as h, l04_srrm4 as neural, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SrcN1Choice(neural.NeuralChoice):
    source = "Borrow PTBP2 1 T unit-factor capture, processing and skipping times for SRC."


f, pair, precursor, bound, included, skipped = (
    cell.stock(nucleus, name, U) for name in (
        "available_hnrnpf", "hnrnpf_hnrnph1", "neuronal_src_pre", "src_n1_enhancer",
        "src_n1_included", "src_n1_skipped",
    )
)
targets = {
    name: (rna, cell.stock(nucleus, "tap_src_" + name, U), cell.stock(cytosol, "src_message_" + name, U),
           cell.stock(cytosol, "src_inactive_" + name, U))
    for name, rna in (("n1", included), ("skip_n1", skipped))
}
parts: tuple[Component, ...] = (
    Access(pool=h.hn).named("hnrnph1_access"),
    Access(pool=pair).named("hnrnpf_h_pair_access"),
    Access(pool=precursor).named("src_n1_access"),
    # Assume 1 T unit-partner assembly and 2 T free pair residence.
    CapPartner(cap=f, partner=h.hn, occupied=pair, association=1 / (U * T)).named("hnrnpf_h_pair"),
    SrcN1Choice(precursor=precursor, factor=pair, bound=bound, included=included, skipped=skipped),
    *(part for name, (rna, loaded, message, inactive) in targets.items() for part in (
        neural.export.HostDelivery(nuclear=rna, receptor=neural.export.tap.pair, loaded=loaded,
                                   message=message).named("src_export_" + name),
        tr.MessageDecay(message=message, inactive=inactive).named("src_decay_" + name),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (f, pair, precursor, bound)}
start.update({s: 0 * U for pools in targets.values() for s in pools})
