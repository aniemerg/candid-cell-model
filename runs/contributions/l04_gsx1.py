"""Q9H4S2. PMID 11731616, human Gsh-1 with rat GHRH promoter
reporter in JEG-3 cells. Borrow activation for an optional human
hypothalamic cohort with permissive cofactors. Count one effective
GSX1 contact. P01286 precursor processing ends here at ER pro-GHRH.
The separate pituitary ligand input remains external.

Vary GSX1 at 0.001 U promoter weight. Compare channels available to
other cargo. Held counts as one channel and one precursor. One
signal peptide accompanies each prohormone. No granule processing
or secretion assumed within the pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr, l05_preprogip as er
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class GhrhSignalRemoval(er.GipSignalRemoval):
    source = "Borrow preproGIP Sec61 capture 1/(U T) and signal peptidase 1/T with 1 U midpoint."


factor, vacant, bound = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "available_gsx1", "ghrh_promoter", "ghrh_gsx1",
))
message, inactive, busy, cargo, held, signal, precursor = cyt = tuple(cell.stock(cytosol, key, U) for key in (
    "ghrh_mrna", "ghrh_inactive", "ghrh_ribosomes", "targeted_preproghrh",
    "sec61_preproghrh", "er_ghrh_signal_peptide", "er_proghrh",
))
parts: tuple[Component, ...] = (
    PromoterBinding(free=factor, vacant=vacant, bound=bound, opened=ac.opened,
                    closed=ac.closed).named("gsx1_ghrh"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("ghrh_induction"),
    tr.MessageDecay(message=message, inactive=inactive).named("ghrh_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=cargo).named("translate_ghrh"),
    GhrhSignalRemoval(cargo=cargo, channel=er.site, occupied=held, enzyme=er.active,
                      processed=precursor, signal=signal),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
