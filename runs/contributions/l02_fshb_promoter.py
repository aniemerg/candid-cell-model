"""PMID 15271874 gonadotrope promoter assays. Select the LHX3a
increment on FSHB with no parallel stimulation of LHB. One effective
promoter unit absorbs multiple binding sites. Assume implicit mRNA
processing, export and ER folding as in l02_tshb_promoter. Leave
the TSHB promoter and FSH receptor absent in the gonadotrope.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_tshb_promoter import ReporterBinding, ReporterOutput, ac, lhx, tr, tx
from runs.contributions.l09_cga import fsh_states
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class FshBetaOutput(ReporterOutput):
    source = "Borrow TSHB 0.001 U responsive promoter weight and shared productive transcription."


site = cell.stock(nucleus, "fshb_promoter", U)
bound = cell.stock(nucleus, "fshb_lhx3a", U)
message, inactive, busy = states = tuple(cell.stock(cytosol, name, U) for name in (
    "fshb_mrna", "fshb_inactive", "fshb_ribosomes",
))
parts: tuple[Component, ...] = (
    ReporterBinding(free=lhx, vacant=site, bound=bound, opened=ac.opened,
                    closed=ac.closed).named("fshb_lhx3a_contact"),
    FshBetaOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("fshb_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy,
                   product=fsh_states[0]).named("translate_fshb"),
)
# Replace the 1 U folded FSHB pulse for a synthesis comparison.
# Track LH assembly at fixed CGA. Free plus occupied promoter is
# constant and one new beta chain enters per translation completion.
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, bound, *states)}
