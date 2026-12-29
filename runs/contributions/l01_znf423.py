"""Conditional neural precursor locus. Compare equal accessible locus
weight (up to 0.01 U) at different ZNF423 input. Track ribosome use
and l11_tulp3 GPCR entry. Count promoter and repressor in the complex,
translated TULP3 in available, membrane and cargo pools plus free loss.
No assumed direction for Smoothened transport.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l11_tulp3 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class TulpRepression(Component):
    source = (
        "Q2M1K9 and PMID 27727273, Zfp423 binds Tulp3 and limits "
        "expression in mouse cerebellar granule cell precursors. Assume "
        "conserved repression at one effective human regulatory element, "
        "no transcription when occupied. Borrow MNT unit binding "
        "and 2 T residence. Fixed nuclear factor cohort."
    )
    factor: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * factor * accessible,
                 per_cycle=[move(1, accessible, blocked), spend(1, factor)])
    leave = cycle(rate=release * blocked, per_cycle=[move(1, blocked, accessible), form(1, factor)])


class TulpTemplate(MNTTemplate):
    source = "Borrow MNT background Pol II weight accounting and rapid message processing and export."


factor = cell.stock(nucleus, "available_znf423", U)
accessible = cell.stock(nucleus, "tulp3_accessible_locus", U)
blocked = cell.stock(nucleus, "znf423_tulp3_locus", U)
message = cell.stock(cytosol, "tulp3_message", U)
inactive = cell.stock(cytosol, "tulp3_inactive_message", U)
engaged = cell.stock(cytosol, "tulp3_ribosomes", U)
parts: tuple[Component, ...] = (
    TulpRepression(factor=factor, accessible=accessible, blocked=blocked),
    TulpTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=accessible, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("tulp3_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=free).named("translate_tulp3"),
    degradation(free, 0.05 / T, source="Assumed 20 T free lifetime, longer than ciliary delivery."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (factor, accessible, blocked, message, inactive, engaged)
}
