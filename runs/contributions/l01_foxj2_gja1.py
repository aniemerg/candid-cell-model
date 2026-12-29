"""An additional FOXJ2 target feeding the shared connexon assembly line.

Q9P0K8. PMID 34914223 mouse promoter ChIP and reporter experiments
support positive Cx43 regulation. Transfer to an optional human
GJA1-permissive state with FOXJ2.L. Vary GJA1 promoter availability
at fixed FOXJ2 and compare CDH1 occupancy and exocyst demand.
Assume both loci accessible only in this coexpression comparison.
Count both bound forms with free FOXJ2, adding retirement losses.
Each post-assembly carrier, including track-bound, holds six chains.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_foxj2 import factor, Foxj2Binding
from runs.contributions.l11_gja1 import er
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ConnexinSite(Foxj2Binding):
    source = "Borrow CDH1 FOXJ2 exchange and accessibility for one GJA1 promoter unit."


class ConnexinTemplate(MNTTemplate):
    source = (
        "Track only the FOXJ2-dependent increment with rapid processing "
        "and export. Allocate up to 0.01 U MNT-style background weight."
    )


class ConnexinMaturation(Component):
    source = "Lump ER insertion and folding over 2 T as for subsequent TGN assembly."
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    rate = parameter(0.5 / T, nonnegative=True)
    fold = flow(source=precursor, target=mature, rate=rate * precursor)


site = cell.stock(nucleus, "gja1_promoter", U)
bound = cell.stock(nucleus, "gja1_foxj2", U)
message, inactive, engaged, precursor = (cell.stock(cytosol, name, U) for name in
    ("gja1_mrna", "inactive_gja1_mrna", "gja1_ribosomes", "nascent_gja1"))
parts: tuple[Component, ...] = (
    ConnexinSite(free=factor, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed),
    ConnexinTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("gja1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_gja1"),
    ConnexinMaturation(precursor=precursor, mature=er),
)
# Optional GJA1 promoter pulse preserves the existing hepatic-only case.
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, bound, message, inactive, engaged, precursor)}
