"""PMID 23382213. Human reporter and zebrafish data support
KCTD15 binding to the AP-2alpha activation domain with retained
DNA binding. Transfer to an optional CDH1 epithelial footprint
as a hypothesis. Preserve both chromatin recruitment and release
rates. Use basal output while masked, as for the SUMO comparison.

At equal RB1 and AP-2alpha vary active KCTD15 units and follow CDH1
RNA delivery to miR-10b. Count two TFAP2A and one effective KCTD15
unit per masked state (oligomer stoichiometry unresolved). Only
occupied also holds one RB1 and one site. Require mask removal
before dimer separation. Leave SUMO-tagged dimers outside this cohort.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_tfap2a as ap, transcription as tx
from runs.contributions.l04_zeb2 import CadherinTranscription, rna, vacant
from runs.contributions.l07_ctbp import CtBPContact
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class MaskedAP2(Component):
    source = "Retain AP2Footprint recruitment 1/(U^2 T) and 0.5/T exit."
    dimer: Stock = reads_amount(U)
    rb: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    bind = cycle(rate=ap.occupancy.recruit * dimer * rb * ac.recruitable.of(site, opened, closed),
                 per_cycle=[spend(1, dimer), spend(1, rb), move(1, site, held)])
    leave = cycle(rate=ap.occupancy.release * held,
                  per_cycle=[form(1, dimer), form(1, rb), move(1, held, site)])


free, pair, occupied = states = tuple(cell.stock(nucleus, k, U) for k in (
    "available_kctd15", "kctd15_tfap2a_dimer", "kctd15_rb1_tfap2a_cdh1",
))
parts: tuple[Component, ...] = (
    # Assume 1 T unit-input encounter, 2 T residence on both forms.
    CtBPContact(reader=free, free=ap.dimer, bound=pair).named("kctd15_dimer"),
    CtBPContact(reader=free, free=ap.bound, bound=occupied).named("kctd15_site"),
    MaskedAP2(dimer=pair, rb=ap.rb1, site=vacant, opened=ac.opened, closed=ac.closed, held=occupied),
    CadherinTranscription(vacant=occupied, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                          actb=tx.actb_available, aldh2=tx.aldh2_available, rna=rna).named("kctd15_basal"),
    *(Access(pool=s).named("kctd15_access_" + str(i)) for i, s in enumerate((*states, ap.bound))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
