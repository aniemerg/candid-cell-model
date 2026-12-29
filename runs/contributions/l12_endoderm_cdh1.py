"""R-HSA-9823995 infers CDH1 regulation from mouse. Compare
MIXL1 in a primitive streak context and SOX17 in definitive endoderm
separately. Treat factor abundance as an upstream signal for an
effective locus state. No direct binding or required co-occupancy
inferred. Disable both contexts in unrelated epithelial pulses.

At equal Pol II compare the shared CDH1 RNA and pro-CDH1 available
to bind plakoglobin. Each responsive state counts once against the
existing CDH1 promoter budget. Other genes see unchanged factor
totals. Existing expression machinery owns all downstream delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_zeb2 as cdh, transcription as tx
from runs.contributions.l07_cdh1 import OccupiedCadherin
from runs.contributions.l07_smad2_mixl1 import mix
from runs.contributions.l07_sox17 import sox
from runs.nuclear_inventory import cell, nucleus


class CadherinResponse(Component):
    source = (
        "Assume 1 T commitment at unit factor and 2 T persistence. "
        "A context weight of one selects the corresponding pulse."
    )
    factor: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    induced: Stock = reads_amount(U)
    context = parameter(0, within=(0, 1))
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=vacant, target=induced, rate=context * on * factor * vacant)
    leave = flow(source=induced, target=vacant, rate=off * induced)


class EndodermOutput(OccupiedCadherin):
    source = "Borrow ARID1A twofold transcription weight and common open fraction for either context."


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, factor in (("streak_mixl1", mix), ("endoderm_sox17", sox)):
    state = cell.stock(nucleus, "cdh1_" + label, U)
    parts += (
        CadherinResponse(factor=factor, vacant=cdh.vacant, induced=state).named(label + "_cdh1_response"),
        EndodermOutput(bound=state, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                       actb=tx.actb_available, aldh2=tx.aldh2_available, rna=cdh.rna).named(label + "_cdh1_output"),
    )
    start[state] = 0 * U
