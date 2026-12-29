"""MORF reads K14 acetylation and writes K23 on accessible tails.

Q8WYB5 RHEA:45948 and PMID 31624313 support H3K23 transfer and
enhancement via acylated H3K14 recognition. Approximate local exposure
by bulk K14ac abundance. It is neither spent nor assumed to occur on
every target tail. Count preassembled KAT6B:BRPF1:ING5:MEAF6 units,
separately allocated from KAT6A. No additional BRPF1 production.

At matched K18 donor allocation and 0.5 U MORF, move 0.5 U K14 from
free to acetylated and compare K23 ubiquitination in l09_uhrf1. The
model predicts higher initial competition for unmodified K23. Preserve
the same 0.25 U cohort across UHRF1 states and shared K23ac, with one
CoA released per transfer. No inferred transcriptional response.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l05_pcaf989 import h3ac
from runs.contributions.l07_k18 import coa, donor
from runs.contributions.l07_kat6a import k23ac
from runs.contributions.l09_uhrf1 import tail
from runs.nuclear_inventory import cell, nucleus


class MorfTransfer(Component):
    source = (
        "Borrow basal KAT6A dilute rate. Assume up to twofold DPF "
        "enhancement with 1 U half-response. Buffer protons."
    )
    morf: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    gain = parameter(1, nonnegative=True)
    write = cycle(
        rate=activity * morf * donor * acceptor * (1 + gain * signal / (1 * U + signal)),
        per_cycle=[move(1, acceptor, marked), move(1, donor, coa)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "competent_kat6b_brpf1", U)
start: dict[Stock, Quantity] = {active: 0 * U}
parts: tuple[Component, ...] = (
    MorfTransfer(morf=active, signal=h3ac, acceptor=tail, marked=k23ac, donor=donor, coa=coa),
    pt.synthesis(active, 0 * U / T, source="Optional MORF sets accessible to this cohort."),
    pt.degradation(active, 0.05 / T, source="Borrow KAT6A effective 20 T lifetime."),
)
