"""P10827. A positive TRE fraction feeds KLF9 expression.

PMC6317531 reports T3 responses in human hepatocytes and receptor
isoform studies in HepG2. Use alpha-1 in an optional thyroid-responsive
epithelial context. Assign equal productivity to the existing CBP-bound
SUMO1 and SUMO3 cohorts. This choice and application of the CDH1 GT
box response in the same cell are assumptions, not a direct T3 to
CDH1 regulatory edge. No additional T3, SUMO or CBP binding event.

At fixed TRE supply compare KLF9 message and CDH1 occupancy with and
without T3. Count both active forms within their existing receptor
totals. Translation supplies free KLF9 with rapid import, retaining
l07_klf9 loss. Count two KLF9 in doubly occupied CDH1.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l07_klf9 import factor
from runs.contributions.l10_thra import active as one
from runs.contributions.l10_thra_sumo3 import active as three
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ThyroidKlf9(Component):
    source = (
        "Assume at most 0.001 U of background Pol II locus weight as "
        "for HES1, half engaged at 1 U active TREs. Include processing "
        "and export in the effective transcript yield."
    )
    first: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    weight = parameter(0.001 * U, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _sites = weight * (first + third) / (half + first + third)
    output = flow(source=external("implicit_nucleotides"), target=message,
                  rate=ac.elongation.turnover * productive * _sites / (actb + aldh2 + 1 * U),
                  publish_total=True)


message, inactive, busy = states = tuple(cell.stock(cytosol, "klf9_" + key, U)
                                        for key in ("message", "inactive", "ribosomes"))
parts: tuple[Component, ...] = (
    ThyroidKlf9(first=one, third=three, productive=ac.productive, actb=tx.actb_available,
                aldh2=tx.aldh2_available, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("klf9_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=factor).named("translate_klf9"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
