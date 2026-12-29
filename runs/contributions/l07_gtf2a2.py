"""GTF2A2 partitions between precursor and processed TFIIA.

P52657 PMID 16537915 supports transcription by uncleaved TFIIA
and processing by Taspase1. PMID 25996597 reports promoter-dependent
differences in NC2 antagonism. With no NC2 state at this locus use
equal dwell and completion weights. Permit cleavage on the assembled
soluble precursor. Assume no cleavage during promoter occupancy.

At fixed gamma input compare uncleaved GTF2A1 pulses with and
without active Taspase1. Precursor pairing competes for gamma but
also supports INHA. Expect redistribution of occupancy without an
obligatory gain in transcription. l07_edf1 counts both held forms
once at the same weight. One cleavage retains the alpha and beta
fragments together with gamma and returns the protease unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_edf1 import precursor
from runs.contributions.l07_gtf2a1 import TfIIaContact, gamma, complex_, bridge
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class TfIIaCut(Component):
    source = "PMID 16537915. Assume 1/T limiting turnover and 1 U midpoint. Buffer water."
    protease: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    k = parameter(1 / T, nonnegative=True)
    cut = cycle(rate=k * protease * intact / (1 * U + intact),
                per_cycle=[move(1, intact, cleaved)], publish_extent=True)


chain, intact, enzyme = states = tuple(cell.stock(nucleus, key, U) for key in (
    "uncleaved_gtf2a1", "uncleaved_tfiia", "active_nuclear_tasp1",
))
parts: tuple[Component, ...] = (
    TfIIaContact(scaffold=chain, partner=gamma, assembled=intact).named("assemble_uncleaved_tfiia"),
    TfIIaContact(scaffold=bridge, partner=intact, assembled=precursor).named("inha_add_uncleaved_tfiia"),
    TfIIaCut(protease=enzyme, intact=intact, cleaved=complex_),
    RemodelerAccess(pool=gamma).named("gtf2a2_access"),
    RemodelerAccess(pool=intact).named("uncleaved_tfiia_access"),
    synthesis(enzyme, 0 * U / T, source="Optional nuclear active Taspase1 input."),
    degradation(enzyme, 0.05 / T, source="Assume 20 T active lifetime as for TFIID."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
