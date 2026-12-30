"""R-HSA-5696815 and human ELAC2 structures (NAR 52, 13434,
2024). Use leader-first order and buffer hydrolysis. l07_pol3.trimmed
counts cumulative transcripts for DTWD2. Track the same cohort by end
status: each released trailer permanently removes one eligible end.
Count cleaved ends across four states plus cumulative CCA departures.

Q96Q11 RHEA:14433. PMID 29454993 in vitro human TRNT1 values in
UniProt are apparent Km 0.11 micromolar for precursor RNA and 230
micromolar for ATP. The precursor and stage match to this mixed
nuclear cohort is uncertain. Use saturating dependence with illustrative
1 U midpoints, without converting assay values to nuclear concentrations.
Assume rapid nucleotide exchange. Compare limiting ATP at fixed CTP
with matched supplies. Follow CC accumulation and XPOT delivery. Each
addition releases one PPi. Borrow RNase P unit-enzyme 1/T trim scale."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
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
    first_c: Stock = reads_amount(U)
    second_c: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    ctp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    # Equal end affinities and rebinding after each step. At unit enzyme,
    # nucleotide and total eligible RNA, process 1.5 U/T to approximate
    # the previous 2 T per three additions under maintained inputs.
    extension = parameter(6 / T, nonnegative=True)
    _scale = extension * trnt1 / (1 * U + cut + first_c + second_c)
    _c = _scale * ctp / (1 * U + ctp)
    _a = _scale * atp / (1 * U + atp)
    trim = cycle(
        rate=hydrolysis * elac2 * vacant.of(trimmed, trailers),
        per_cycle=[form(1, trailers), form(1, cut)], publish_extent=True,
    )
    add_c = cycle(rate=_c * cut,
                  per_cycle=[move(1, cut, first_c), spend(1, ctp), form(1, ppi)], publish_extent=True)
    add_cc = cycle(rate=_c * first_c,
                   per_cycle=[move(1, first_c, second_c), spend(1, ctp), form(1, ppi)], publish_extent=True)
    extend = cycle(rate=_a * second_c,
                   per_cycle=[move(1, second_c, extended), spend(1, atp), form(1, ppi)], publish_extent=True)


elac2 = cell.stock(nucleus, "active_elac2", U)
trnt1 = cell.stock(nucleus, "active_trnt1", U)
trailers = cell.stock(nucleus, "trna_trailers_released", U)
cut = cell.stock(nucleus, "trna_end_before_cca", U)
first_c = cell.stock(nucleus, "trna_end_after_first_c", U)
second_c = cell.stock(nucleus, "trna_end_after_second_c", U)
extended = cell.stock(nucleus, "trna_cca_end", U)
reaction = NuclearEndProcessing(
    elac2=elac2,
    trnt1=trnt1,
    trailers=trailers,
    cut=cut,
    first_c=first_c,
    second_c=second_c,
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
    first_c: 0 * U,
    second_c: 0 * U,
    extended: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_elac2 = measured_lifetime("ELAC2", elac2)
parts = life_elac2.renew(parts)
start.update(life_elac2.start)
