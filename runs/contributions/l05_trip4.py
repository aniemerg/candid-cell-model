"""Q15650. PMID 10454579 reports ASC-1 binding to CBP/p300
and nuclear receptor coactivation. Assign a finite nuclear TRIP4
cohort to other accessible receptor sites where it can retain p300.
This tests cofactor competition with the existing ESR1-TFF1 cycle.
It does not establish direct regulation or repression of TFF1 by
TRIP4. Borrow SRC1 binding rates (1/(U T), 0.5/T release).
One p300 and TRIP4 unit remain unavailable per occupied complex.

Use 1 T for effective maturation and export. Translate the induced
message with shared loading and decay parameters. Track only the
nascent precursor before secretion, with assumed 20 T lifetime.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l04_esr1 import rna
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class ASC1Recruitment(BAF45Binding):
    source = __doc__


class TFF1Export(Component):
    source = __doc__
    nuclear: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    export = flow(source=nuclear, target=message, rate=transit * nuclear, publish_total=True)


sites = cell.stock(nucleus, "receptor_associated_trip4", U)
bound = cell.stock(nucleus, "receptor_trip4_p300", U)
message = cell.stock(cytosol, "tff1_mrna", U)
inactive = cell.stock(cytosol, "tff1_inactive_mrna", U)
engaged = cell.stock(cytosol, "tff1_ribosomes", U)
precursor = cell.stock(cytosol, "tff1_precursor", U)
parts: tuple[Component, ...] = (
    ASC1Recruitment(scaffold=sites, partner=p300, assembled=bound),
    TFF1Export(nuclear=rna, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("tff1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("tff1_translation"),
    degradation(precursor, 0.05 / T, source="Borrow the illustrative CP precursor lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sites, bound, message, inactive, engaged, precursor)}
