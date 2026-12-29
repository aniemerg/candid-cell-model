"""Nucleic Acids Res 51:870 (2023), Fig 4. Normoxic SRSF4 binding
and reduced SRSF6 output motivate enhanced poison cassette inclusion.
PMC4379411 supports human unproductive splicing and NMD. Transfer the
direction only to a supplied precursor. At fixed splice completion time
vary competent SRSF4. Count one RNA in either full-length template or
the surveillance pathway. Follow EJC occupancy and ribosome use.

Pool export and initial termination with delivery to the candidate pool.
Only productive templates yield competent SRSF6. Assume rapid nuclear
return of translated protein. Fig 4 also supports SRSF6 autoregulation.
Assume the two factors compete for one equivalent regulatory position
with equal affinity. Compare early and late precursor pulses at fixed
SRSF4. Nuclear SRSF6 tracks translation completions minus turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import translation as tr, l10_upf3b as surveillance
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


from runs.protein_turnover import degradation


class SrPoisonChoice(Component):
    source = (
        "Assume rapid occupancy with 0.5 U midpoint. Illustrative basal "
        "inclusion 0.1 and maximal 0.6, mean 1 T choice like CLK1."
    )
    pre: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    feedback: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    candidate: Stock = reads_amount(U)
    rate = parameter(1 / T, nonnegative=True)
    _included = 0.1 + 0.5 * (factor + feedback) / (0.5 * U + factor + feedback)
    include = flow(source=pre, target=candidate, rate=rate * pre * _included)
    skip = flow(source=pre, target=productive, rate=rate * pre * (1 - _included))


pre = cell.stock(nucleus, "srsf6_precursor", U)
factor = cell.stock(nucleus, "competent_srsf4", U)
message = cell.stock(cytosol, "productive_srsf6_mrna", U)
busy = cell.stock(cytosol, "srsf6_ribosomes", U)
product = cell.stock(nucleus, "competent_srsf6", U)
parts: tuple[Component, ...] = (
    Access(pool=pre).named("srsf6_splice_access"),
    SrPoisonChoice(pre=pre, factor=factor, feedback=product, productive=message, candidate=surveillance.message),
    degradation(product, 0.1 / T, source="Borrow 10 T SRSF3 lifetime. Translation alone supplies SRSF6."),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=product).named("srsf6_translation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pre, factor, message, busy, product)}

