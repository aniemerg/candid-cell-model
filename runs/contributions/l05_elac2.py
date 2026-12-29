"""R-HSA-5696815 and human ELAC2 structures (NAR 52, 13434,
2024). Use leader-first order and buffer hydrolysis. l07_pol3.trimmed
counts cumulative transcripts for DTWD2. Track the same cohort by end
status: each released trailer permanently removes one eligible end.
Uncut plus cut plus extended equals cumulative leaderless RNA.

Borrow 1/T cleavage at unit enzyme from RNase P and pooled TRNT1
extension (2 T at unit inputs) from l05_angel2. Nuclear TRNT1 acts
before export, separate from cytosolic repair. Assume fast nucleotide
exchange. Resolve ends only, without assuming splicing or charging."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l04_dtwd2 import vacant
from runs.contributions.l07_pol3 import trimmed
from runs.contributions.l12_sgpl1 import ctp
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l05_dtd1 import ppi


class NuclearEndProcessing(Component):
    source = __doc__
    elac2: Stock = reads_amount(U)
    trnt1: Stock = reads_amount(U)
    trailers: Stock = reads_amount(U)
    cut: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    ctp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    extension = parameter(0.5 / (U * U * U * T), nonnegative=True)
    trim = cycle(
        rate=hydrolysis * elac2 * vacant.of(trimmed, trailers),
        per_cycle=[form(1, trailers), form(1, cut)], publish_extent=True,
    )
    extend = cycle(
        rate=extension * trnt1 * cut * ctp * atp,
        per_cycle=[spend(1, cut), spend(2, ctp), spend(1, atp),
                   form(1, extended), form(3, ppi)], publish_extent=True,
    )


elac2 = cell.stock(nucleus, "active_elac2", U)
trnt1 = cell.stock(nucleus, "active_trnt1", U)
trailers = cell.stock(nucleus, "trna_trailers_released", U)
cut = cell.stock(nucleus, "trna_end_before_cca", U)
extended = cell.stock(nucleus, "trna_cca_end", U)
reaction = NuclearEndProcessing(
    elac2=elac2,
    trnt1=trnt1,
    trailers=trailers,
    cut=cut,
    extended=extended,
    trimmed=trimmed,
    ctp=ctp,
    atp=atp_c,
    ppi=ppi,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (elac2, trnt1,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    elac2: 1 * U,
    trnt1: 1 * U,
    trailers: 0 * U,
    cut: 0 * U,
    extended: 0 * U,
}
