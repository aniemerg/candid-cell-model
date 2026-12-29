"""R-HSA-1592251. PMID 19951946 human NRF-2 binding and
regulation at the MTERF1 promoter. PMID 23562081 mouse evidence
for limiting light-strand transcription into antisense rRNA.
Transfer direction only. Do not infer activation of rRNA synthesis.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_gabp import dimer
from runs.contributions.l03_slc25a36 import polrmt
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class TerminationExpression(Component):
    source = (
        "One effective GABP dimer per promoter. Match TFB1M unit "
        "binding, output and import rates. Pool RNA processing and export."
    )
    factor: Stock = reads_amount(U)
    locus: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * factor * locus,
                 per_cycle=[spend(1, factor), move(1, locus, bound)])
    reset = cycle(rate=turnover * bound,
                  per_cycle=[form(1, factor), move(1, bound, locus)])
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=turnover * bound, publish_total=True)
    import_factor = flow(source=precursor, target=active, rate=turnover * precursor)


class LightTermination(Component):
    source = (
        "Resolve only the release decision on a finite late transcription "
        "cohort. Assume rapid site occupancy with midpoint 1 U. Allow "
        "one T for passage and four additional T before readthrough "
        "polymerase returns. Upstream synthesis and NTP use implicit."
    )
    factor: Stock = reads_amount(U)
    approaching: Stock = reads_amount(U)
    downstream: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    encounter = parameter(1 / T, nonnegative=True)
    recovery = parameter(0.25 / T, nonnegative=True)
    stop = flow(source=approaching, target=available,
                rate=encounter * approaching * factor / (1 * U + factor), publish_total=True)
    bypass = flow(source=approaching, target=downstream,
                  rate=encounter * approaching * (1 * U) / (1 * U + factor), publish_total=True)
    finish = flow(source=downstream, target=available, rate=recovery * downstream)


locus = cell.stock(nucleus, "mterf1_promoter", U)
bound = cell.stock(nucleus, "mterf1_gabp", U)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "mterf1_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
active, approaching, downstream = (
    cell.stock(matrix, name, U) for name in ("active_mterf1", "polrmt_at_mterf1_site", "antisense_rrna_polrmt")
)
parts: tuple[Component, ...] = (
    TerminationExpression(factor=dimer, locus=locus, bound=bound, message=message,
                          precursor=precursor, active=active),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_mterf1"),
    tr.MessageDecay(message=message, inactive=inactive).named("mterf1_decay"),
    degradation(active, 0.05 / T, source="Borrow POLRMT 20 T lifetime."),
    LightTermination(factor=active, approaching=approaching, downstream=downstream, available=polrmt),
    Access(pool=approaching).named("mterf1_passage_access"),
)
# Shift a fraction of initial POLRMT into approaching. Released
# polymerase returns to matrix CTP use. Count both engaged states.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (locus, bound, message, inactive, engaged, precursor, active, approaching, downstream)
}
