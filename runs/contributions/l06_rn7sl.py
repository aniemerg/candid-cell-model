"""Resolve the Alu-first arm of SRP biogenesis. Nuclear SRP9/14 can
instead join a supplied SRP68/72-loaded RNA via l05_srp9. Each arm
uses one dimer per particle. Count 7SL through export and cargo docking.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, move, parameter, reads_amount, spend
from runs.contributions import l07_pol3 as pol
from runs.contributions.l05_srp9 import imported
from runs.contributions.l06_srp72 import core
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class AluFirst(Component):
    source = (
        "PMID 7730321 human SRP9/14 RNA binding. PMID 11089964 SRP "
        "membership. Assume nuclear dimer binding exposes the existing "
        "SRP68 acceptor with no direct protein contact required. Borrow "
        "l05_srp9 1/(U T) encounter, no release during assembly."
    )
    dimer: Stock = reads_amount(U)
    transcript: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=binding * transcript * dimer,
                 per_cycle=[move(1, transcript, acceptor), spend(1, dimer)], publish_extent=True)


sites, writing, transcript = (
    cell.stock(nucleus, name, U) for name in ("rn7sl_ready_sites", "pol3g_rn7sl", "free_7sl_rna")
)
# PMID 2323574 human 7SL transcription in extracts. Assume promoter
# factors permissive and POLR3G competent. Approximate four tRNA
# lengths at the l07_pol3 transit rate, with rapid end processing.
parts: tuple[Component, ...] = (
    pol.PolIIITranscription(free=pol.pol3g, template=sites, engaged=writing,
                            opened=pol.ac.opened, closed=pol.ac.closed, precursor=transcript,
                            completion=0.5 / T).named("transcribe_rn7sl"),
    Access(pool=imported).named("nuclear_srp9_14_access"),
    AluFirst(dimer=imported, transcript=transcript, acceptor=core),
)
start: dict[Stock, Quantity] = {sites: 0 * U, writing: 0 * U, transcript: 0 * U}
