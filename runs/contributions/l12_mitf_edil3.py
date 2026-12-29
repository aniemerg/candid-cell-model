"""R-HSA-9926486 and PMID 33438577. Transfer the direction of MITF
regulation from chromatin and expression studies to an optional
EDIL3-expressing cohort. Supply 0.001 U sites as in CDH1 for this
comparison. At matched beta3 follow DEL-1 secretion and vitronectin
capture across MITF inputs. Vacant plus occupied sites are conserved.
Each occupied site holds one nuclear MITF-M dimer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l01_edil3 import er
from runs.contributions.l04_zeb2 import CadherinTranscription
from runs.contributions.l05_mitf import free, PmelDelivery
from runs.contributions.l12_mitf_cdh1 import MitfContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Edil3Basal(CadherinTranscription):
    source = "Borrow basal CDH1 Pol II weight. Assume full occlusion while occupied."


class Edil3Delivery(PmelDelivery):
    source = "Borrow PMEL export 1/T and maturation 0.5/T, lump ER entry and folding."


vacant, bound, rna = (cell.stock(nucleus, "edil3_" + name, U)
                      for name in ("vacant", "mitf", "rna"))
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "edil3_" + name, U)
    for name in ("mrna", "short_tail", "ribosomes", "precursor")
)
parts: tuple[Component, ...] = (
    MitfContact(free=free, vacant=vacant, bound=bound,
                opened=ac.opened, closed=ac.closed).named("mitf_edil3_binding"),
    Edil3Basal(vacant=vacant, opened=ac.opened, closed=ac.closed, productive=ac.productive,
               actb=tx.actb_available, aldh2=tx.aldh2_available, rna=rna),
    Edil3Delivery(rna=rna, message=message, precursor=precursor, product=er),
    tr.MessageDecay(message=message, inactive=inactive).named("edil3_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_edil3"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vacant, bound, rna, message, inactive, engaged, precursor)}
