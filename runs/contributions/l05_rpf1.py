"""Q9H9Y2, nucleolar localization PMID 12429849. Transfer the
yeast solvent-side Nsa1-Rrp1-Rpf1-Mak16 module hypothesis
(Kater et al., Cell 2017, PII S0092867417314290) to a selected
human pre-LSU fraction. Assume RRP1 and MAK16 permissive.
Reserve WDR74 with the RNA until MTR4 presentation, then release
RPF1. Order relative to NVL2 recruitment is provisional. No direct
binary contact or enzymatic cleavage assigned to RPF1.

Use instead of equal l06_nvl.substrate, varying RPF1 at matched
NVL2 to follow MTR4 availability for early spacer excision.
Count occupied in WDR74, RPF1 and large RNA inventories. Borrow
unit-input 1 T NVL recruitment at each encounter. Closed RPF1 pulse,
no conversion of bulk hepatocyte copies to free protein."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import move
from runs.contributions.l06_nvl import wdr74, mtr4, presented


class LargeModule(Component):
    source = __doc__
    rpf1: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    wdr74: Stock = reads_amount(U)
    mtr4: Stock = reads_amount(U)
    presented: Stock = reads_amount(U)
    assemble = parameter(1 / (U * U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=assemble * rpf1 * wdr74 * precursor,
                    per_cycle=[move(1, precursor, occupied), spend(1, rpf1), spend(1, wdr74)])
    present = cycle(rate=exchange * occupied * mtr4,
                    per_cycle=[move(1, occupied, presented), spend(1, mtr4), form(1, rpf1)],
                    publish_extent=True)


rpf1 = cell.stock(nucleus, "free_nucleolar_rpf1", U)
precursor = cell.stock(nucleus, "lsu_pending_rpf1", U)
occupied = cell.stock(nucleus, "wdr74_rpf1_pre_lsu", U)
reaction = LargeModule(
    rpf1=rpf1,
    precursor=precursor,
    occupied=occupied,
    wdr74=wdr74,
    mtr4=mtr4,
    presented=presented,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    rpf1: 0 * U,
    precursor: 0 * U,
    occupied: 0 * U,
}
