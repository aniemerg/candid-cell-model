"""O43829. ZBTB14 repression of FMR1 in an optional neuronal cohort.

PMID 17714511 distinguishes purified ZF5 binding from endogenous
human FMR1 repression. Assume the same effect in neurons, one
effective repressor per competent site and complete exclusion of
productive transcription while held. Model only accessible ordinary
alleles. Neither repeat length nor DNA methylation is varied.

Supply 0.001 U competent template with and without nuclear ZBTB14.
Follow newly translated FMRP into the soluble pool shared with CYFIP1
release. Count one chain with FXR1 or FXR2, two per homodimer including
paused MAP1B ribosomes. Increasing occupancy reduces new input while
existing partner exchange can still feed translation control.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l06_cyfip1 import released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class FmrRepression(PromoterBinding):
    source = "Assume 1/(U T) encounter and 2 T residence at accessible FMR1 during a stable ZBTB14 pulse."


class FmrOutput(MNTTemplate):
    source = "Borrow MNT free template weight. Fold processing and export into cytosolic RNA arrival."


factor, site, bound = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "available_zbtb14", "fmr1_vacant", "fmr1_zbtb14",
))
message, inactive, busy = cyt = tuple(cell.stock(cytosol, "fmr1_" + key, U)
                                     for key in ("message", "inactive", "ribosomes"))
parts: tuple[Component, ...] = (
    FmrRepression(free=factor, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed),
    FmrOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=site, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("fmr1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=released).named("translate_fmr1"),
    degradation(released, 0.05 / T, source="Assume free lifetime twice the 10 T FXR1 pair dwell."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
