"""R-HSA-1592251. PMID 19951946 human NRF-2 binding and
regulation at the MTERF1 promoter. PMID 23562081 mouse evidence
for limiting light-strand transcription into antisense rRNA.
Transfer direction only. Do not infer activation of rRNA synthesis.
PMID 15087485 (rat protein, and natural human protein) finds DNA
binding unchanged by phosphorylation while only the phosphorylated
form terminates. Import therefore delivers an unmarked factor. Both
forms compete for the same site. Only the marked one stops POLRMT.
l03_mterf1_phospho converts between them.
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
        "Q99551 PMID 20550934 human DNA-bound MTERF1. One "
        "monomer per accessible termination site. Lump DNA "
        "distortion into binding. Preserve 1 U midpoint with "
        "unit association and one T residence. Assume one T "
        "encounter at unit total sites, termination on occupied "
        "sites only and 4 T additional travel on bypass. NTPs buffered. "
        "Unphosphorylated factor binds and leaves with the same slopes "
        "and is passed like a vacant site (PMID 15087485, direction "
        "measured, equal slopes and complete loss of stopping assumed)."
    )
    factor: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    silent: Stock = reads_amount(U)
    approaching: Stock = reads_amount(U)
    downstream: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    encounter = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * factor * vacant,
                 per_cycle=[move(1, vacant, occupied), spend(1, factor)])
    leave = cycle(rate=dissociation * occupied,
                  per_cycle=[move(1, occupied, vacant), form(1, factor)])
    bind_unmarked = cycle(rate=association * unmarked * vacant,
                          per_cycle=[move(1, vacant, silent), spend(1, unmarked)])
    leave_unmarked = cycle(rate=dissociation * silent,
                           per_cycle=[move(1, silent, vacant), form(1, unmarked)])
    recovery = parameter(0.25 / T, nonnegative=True)
    stop = flow(source=approaching, target=available,
                rate=encounter * approaching * occupied, publish_total=True)
    bypass = flow(source=approaching, target=downstream,
                  rate=encounter * approaching * (vacant + silent), publish_total=True)
    finish = flow(source=downstream, target=available, rate=recovery * downstream)


locus = cell.stock(nucleus, "mterf1_promoter", U)
bound = cell.stock(nucleus, "mterf1_gabp", U)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "mterf1_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
active, approaching, downstream = (
    cell.stock(matrix, name, U) for name in ("active_mterf1", "polrmt_at_mterf1_site", "antisense_rrna_polrmt")
)
vacant = cell.stock(matrix, "available_mterf1_site", U)
occupied = cell.stock(matrix, "dna_bound_mterf1", U)
# active_mterf1 and dna_bound_mterf1 are the phosphorylated, terminating
# forms. These two are the same chain without its phosphates.
unmarked = cell.stock(matrix, "unphosphorylated_mterf1", U)
silent = cell.stock(matrix, "dna_bound_unphosphorylated_mterf1", U)
parts: tuple[Component, ...] = (
    TerminationExpression(factor=dimer, locus=locus, bound=bound, message=message,
                          precursor=precursor, active=unmarked),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_mterf1"),
    tr.MessageDecay(message=message, inactive=inactive).named("mterf1_decay"),
    degradation(active, 0.05 / T, source="Borrow POLRMT 20 T lifetime."),
    Access(pool=active).named("free_mterf1_access"),
    degradation(unmarked, 0.05 / T, source="Assume the loss of the phosphorylated free factor."),
    Access(pool=unmarked).named("free_unphosphorylated_mterf1_access"),
    LightTermination(factor=active, unmarked=unmarked, vacant=vacant, occupied=occupied, silent=silent,
                     approaching=approaching, downstream=downstream, available=polrmt),
    Access(pool=approaching).named("mterf1_passage_access"),
    Access(pool=vacant).named("vacant_mterf1_site_access"),
)
# Shift a fraction of initial POLRMT into approaching. Released
# polymerase returns to matrix CTP use. Count both engaged states.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (locus, bound, message, inactive, engaged, precursor, active, approaching, downstream)
}
# One illustrative accessible site cohort. Each occupied site
# retains a factor across encounters. Released POLRMT can initiate again.
start.update({vacant: 1 * U, occupied: 0 * U, unmarked: 0 * U, silent: 0 * U})
