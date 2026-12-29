"""Compete for a finite cytosolic CDKN1B template cohort.

R03 Q14671 GO:0003730 IDA 423750–3. Human cell data (PMID 20818387)
support PUM1-assisted access of miR-221/222 to CDKN1B RNA. Assume
competent PUM1 and available silencing factors during this interval.
Represent repression as loss of initiation access while bound, followed
by either reversal or commitment to the inactive pool. This split and
the timing are hypotheses. Existing engagements can finish after capture.

Initial RNA and PUM1 are closed pulses. At 0.1 U PUM1, assume capture
on the 1 T translation scale, competing with 0.25/T basal inactivation.
Use the shared baseline for further inactive RNA clearance. Give release
and silencing equal 1/T hazards. The protein output is newly translated
p27, distinct from the prephosphorylated nuclear SKP2 substrate.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PumCapture(Component):
    source = "PMID 20818387. Conserve PUM1 and route silenced messages into existing decay logic."
    message: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    capture = parameter(10 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    silencing = parameter(1 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    templates = share(message, capacity=ceiling * message, grant=proportional)
    outcomes = share(bound, capacity=ceiling * bound, grant=proportional)
    bind = cycle(
        rate=capture * factor * message,
        per_cycle=[spend(1, message), spend(1, factor), form(1, bound)],
    )
    detach = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, factor), form(1, message)],
    )
    silence = cycle(
        rate=silencing * bound,
        per_cycle=[spend(1, bound), form(1, factor), form(1, inactive)], publish_extent=True,
    )


message = cell.stock(cytosol, "cdkn1b_mrna", U)
pum1 = cell.stock(cytosol, "available_pum1", U)
bound = cell.stock(cytosol, "pum1_cdkn1b", U)
inactive = cell.stock(cytosol, "inactive_cdkn1b", U)
engaged = cell.stock(cytosol, "cdkn1b_ribosomes", U)
p27 = cell.stock(cytosol, "new_p27", U)
capture = PumCapture(message=message, factor=pum1, bound=bound, inactive=inactive)
decay = tr.MessageDecay(message=message, inactive=inactive).named("cdkn1b_decay")
translation = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=p27,
).named("translate_cdkn1b")
parts: tuple[Component, ...] = (capture, decay, translation)
start: dict[Stock, Quantity] = {
    message: 0.2 * U, pum1: 0.1 * U, bound: 0 * U, inactive: 0 * U, engaged: 0 * U, p27: 0 * U,
}
