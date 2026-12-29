"""A K10-containing TFAP2A dimer can lose its CDH1 activation increment.

R-HSA-3234081 and PMID 12072434, 21375726 support UBC9-dependent
SUMO1 transfer to isoform 1a and context-dependent transcriptional
effects. Select an optional all-1a cohort. Assume one sentinel tag per
dimer is sufficient and does not alter RB1 binding. At CDH1 use basal
output for the modified complex as a sensitivity assumption. A direct
K10-dependent change on that promoter has not been established.

Count two TFAP2A units and one tag in each modified state, plus one
RB1 and one promoter in the occupied state. Require editing before
dimer dissociation. Both CDH1 routes supply the same RNA stock.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_tfap2a as ap, transcription as tx
from runs.contributions.l04_zeb2 import CadherinTranscription, rna, vacant
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_arf import charged, free, released
from runs.nuclear_inventory import cell, nucleus


class Ap2Sumo(Component):
    source = (
        "Assume direct 1/T transfer at unit charged UBC9 for competent "
        "dimers, ARF 0.5/T editing and original TFAP2A recruitment rates."
    )
    dimer: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    rb: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    competence = parameter(0, within=(0, 1))
    k = parameter(1 / (U * T), nonnegative=True)
    edit = parameter(0.5 / T, nonnegative=True)
    transfer = cycle(rate=competence * k * dimer * loaded,
                     per_cycle=[move(1, dimer, tagged), move(1, loaded, spent)])
    restore = cycle(rate=edit * tagged, per_cycle=[move(1, tagged, dimer), form(1, sumo)])
    recruit = cycle(rate=ap.occupancy.recruit * tagged * rb * ac.recruitable.of(site, opened, closed),
                    per_cycle=[spend(1, tagged), spend(1, rb), move(1, site, held)])
    release = cycle(rate=ap.occupancy.release * held,
                    per_cycle=[form(1, tagged), form(1, rb), move(1, held, site)])


tagged = cell.stock(nucleus, "sumo1_tfap2a_dimer", U)
held = cell.stock(nucleus, "rb1_sumo1_tfap2a_cdh1", U)
parts: tuple[Component, ...] = (
    Ap2Sumo(dimer=ap.dimer, tagged=tagged, loaded=charged, spent=free, sumo=released,
            site=vacant, rb=ap.rb1, opened=ac.opened, closed=ac.closed, held=held),
    RemodelerAccess(pool=tagged).named("sumo_ap2_access"),
    CadherinTranscription(vacant=held, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                          actb=tx.actb_available, aldh2=tx.aldh2_available, rna=rna).named("sumo_ap2_output"),
)
start: dict[Stock, Quantity] = {tagged: 0 * U, held: 0 * U}
