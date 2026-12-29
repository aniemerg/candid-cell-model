"""R-HSA-9926523. PMID 33438577 binding and expression data in
cell lines suggest repression. Transfer direction only to a candidate
coexpressing neural crest pulse with the reverse edge from PMID
22186729. At matched SOX2 locus supply compare MITF-M occupancy
and PMEL output with different initial MITF-M. Count one MITF dimer
and promoter per occupied locus. Use existing SOX2 loss and leave
the alternative effective protein supply at zero.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l05_mitf import free, PmelDelivery
from runs.contributions.l05_sox2 import free as sox2
from runs.contributions.l12_mitf_cdh1 import MitfContact
from runs.contributions.l12_mitf_edil3 import Edil3Basal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Sox2Arrival(PmelDelivery):
    source = (
        "Borrow 1 T mRNA export and assume 2 T folding and nuclear "
        "entry. Use EDIL3 basal Pol II allocation with full repression "
        "on occupancy. Omit a separate cytosolic protein sink."
    )


vacant, bound, rna = (cell.stock(nucleus, "sox2_" + name, U)
                      for name in ("promoter", "promoter_mitf_m", "rna"))
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "sox2_" + name, U)
    for name in ("mrna", "short_tail", "ribosomes", "precursor")
)
parts: tuple[Component, ...] = (
    MitfContact(free=free, vacant=vacant, bound=bound,
                opened=ac.opened, closed=ac.closed).named("mitf_sox2_repression"),
    Edil3Basal(vacant=vacant, opened=ac.opened, closed=ac.closed, productive=ac.productive,
               actb=tx.actb_available, aldh2=tx.aldh2_available, rna=rna).named("sox2_basal"),
    Sox2Arrival(rna=rna, message=message, precursor=precursor, product=sox2),
    tr.MessageDecay(message=message, inactive=inactive).named("sox2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_sox2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vacant, bound, rna, message, inactive, engaged, precursor)}
