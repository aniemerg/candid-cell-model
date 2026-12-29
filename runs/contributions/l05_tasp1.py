"""Q9H6P5 PMID 14636557 two cuts yield associated KMT2A fragments.
PMC6317322 human cell work motivates longer survival of uncleaved
complexes. Assume half the processed loss hazard and equal H3K4
activity before cleavage. Track a finite extra intact core pulse,
retaining basal completed supply in l07_kmt2a. Count held complexes
toward both TASP1 and KMT2A. Exclude methyl transfer while engaged.
Borrow TFIIA 1/T processing per cut, collapsing both into one 2 T
residence with unit encounter. Compare TFIIA processing and SAM use.
Water and release of small intervening material implicit."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import move
from runs.protein_turnover import degradation
from runs.contributions import l07_kmt2a as k
from runs.contributions.l07_gtf2a2 import enzyme
from runs.contributions.l09_turnover import Access


class TaspaseProcessing(Component):
    source = __doc__
    intact: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    process = parameter(0.5 / T, nonnegative=True)
    engage = cycle(rate=bind * intact * protease,
                   per_cycle=[move(1, intact, held), spend(1, protease)], publish_extent=True)
    cleave = cycle(rate=process * held,
                   per_cycle=[move(1, held, mature), form(1, protease)], publish_extent=True)


intact = cell.stock(nucleus, "uncleaved_kmt2a_complex", U)
held = cell.stock(nucleus, "tasp1_kmt2a_complex", U)
reaction = TaspaseProcessing(
    intact=intact,
    held=held,
    protease=enzyme,
    mature=k.kmt2a,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=enzyme).named("tasp1_access"),
    Access(pool=intact).named("uncleaved_kmt2a_access"),
    degradation(intact, 0.025 / T, source="Assume 40 T intact mean lifetime."),
    *(k.K4Transfer(enzyme=intact, substrate=a, product=b, donor=k.sam, spent=k.sah,
                   opened=k.ac.opened, closed=k.ac.closed).named(name)
      for a, b, name in ((k.me0, k.me1, "intact_kmt2a_mono"), (k.me1, k.me2, "intact_kmt2a_di"))),
)
start: dict[Stock, Quantity] = {
    intact: 0 * U,
    held: 0 * U,
}
