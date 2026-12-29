"""P55769, PMC134055 hierarchical box C/D particle assembly
and PMID 34516797 human SSU processome. Assume a SNORD52
cohort can receive one free 15.5K binding unit before FBL and
NOP56. Other accessory factors permissive. Its reversible arrival
competes with NUFIP1 capture for U3. Replace an equal preloaded
SNORD52 input. Follow 28S Um3904 and U3 availability as free
SNU13 varies. Count one SNU13 per loaded guide, retaining it in
retirement products. Borrow 1 T unit capture and 4 T residence
from GuideFblLoading."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import move
from runs.contributions.l06_nufip1 import snu
from runs.contributions.l01_nop56 import guide
from runs.contributions.l09_turnover import Access


class SnuGuideChoice(Component):
    source = __doc__
    transcript: Stock = reads_amount(U)
    snu: Stock = reads_amount(U)
    guide: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    recruit = cycle(rate=bind * snu * transcript,
                    per_cycle=[move(1, transcript, guide), spend(1, snu)],
                    publish_extent=True)
    detach = cycle(rate=release * guide,
                   per_cycle=[move(1, guide, transcript), form(1, snu)])


transcript = cell.stock(nucleus, "snord52_before_snu13", U)
reaction = SnuGuideChoice(
    transcript=transcript,
    snu=snu,
    guide=guide,
)
parts: tuple[Component, ...] = (reaction, Access(pool=snu).named("snu13_choice"),
    Access(pool=guide).named("snu13_snord52_access"),)
start: dict[Stock, Quantity] = {
    transcript: 0 * U,
}
