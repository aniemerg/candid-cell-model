"""Recruit TADA3-bearing PCAF to the estrogen-responsive TFF1 site.

O75528 PMID 15496419 reports human ADA3 association with ER and
occupancy and increased output at pS2. Select intact KAT2B-SAGA
(CPX-6802) as the TADA3 carrier. Assume one local H3K9 transfer
is sufficient to enter a productive state alternative to the direct
p300 route. Neither carrier specificity nor obligatory acetylation
is established. Use the rDNA PCAF bulk histone sampling convention.

At matched ESR1 and PCAF vary acetyl-CoA. Follow TFF1 precursor,
rDNA capture and BRD4-readable H3K9ac. Each docked site withholds
one PCAF complex and one receptor dimer. Return the complex intact
on transfer, place one mark into the existing pool and retain the
receptor until reset. No second TADA3 supply or local histone pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_esr1 as locus, l07_pcaf as writer, l07_saga as histone, transcription as tx
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class AdaContact(BAF45Binding):
    source = "PMID 15496419. Match SRC1 1/(U T) capture and 2 T residence at TFF1."


class AdaActivation(Component):
    source = "Borrow rDNA transfer law and TFF1 1 T productive dwell with rapid histone exchange."
    held: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    lysine: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    off = parameter(1 / T, nonnegative=True)
    write = cycle(rate=writer.writer.activity * held * donor * lysine,
                  per_cycle=[move(1, held, productive), form(1, enzyme),
                             move(1, donor, coa), move(1, lysine, marked)], publish_extent=True)
    clear = cycle(rate=off * productive, per_cycle=[move(1, productive, refractory), form(1, receptor)])


held = cell.stock(nucleus, "tff1_esr1_tada3_pcaf", U)
productive = cell.stock(nucleus, "tff1_esr1_after_pcaf", U)
parts: tuple[Component, ...] = (
    AdaContact(scaffold=locus.bound, partner=writer.pcaf, assembled=held),
    RemodelerAccess(pool=held).named("tff1_tada3_access"),
    AdaActivation(held=held, enzyme=writer.pcaf, productive=productive, receptor=locus.esr1,
                  refractory=locus.resetting, donor=histone.acetyl_coa, coa=histone.coa,
                  lysine=histone.k9_free, marked=histone.k9_ac),
    locus.TFF1Induction(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                        available=productive, message=locus.rna).named("tff1_tada3_output"),
)
start: dict[Stock, Quantity] = {held: 0 * U, productive: 0 * U}
