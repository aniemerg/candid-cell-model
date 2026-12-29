"""An optional cohort of TTF1-loaded rDNA termini draws from the
existing productive Pol I allocation. The implicit-terminator channel
in l04_cavin1 competes for nuclear PTRF. Count polymerase and nascent
RNA in the paused state, then one extended 47S per release to DDX27.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_cavin1 import extended, factor
from runs.contributions.l07_sl1 import productive, pol1_free
from runs.nuclear_inventory import cell, nucleus


class TerminatorPause(Component):
    source = (
        "PMID 9582279 mouse Pol I paused-template assays. Transfer the "
        "two-step mechanism to a human nuclear subset. Count one TTF1 "
        "site per pause, still DNA-bound after release. Borrow 0.25 "
        "accessible fraction and 1/(U T) encounters from l04_cavin1. "
        "Assume rapid PTRF turnover on these pre-paused complexes. "
        "Nuclear PTRF retained, no exchange with caveolae in this pulse."
    )
    elongating: Stock = reads_amount(U)
    terminator: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    ptrf: Stock = reads_amount(U)
    polymerase: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    arrival = parameter(0.25 / (U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    arrest = cycle(rate=arrival * elongating * terminator,
                   per_cycle=[move(1, elongating, paused), spend(1, terminator)])
    finish = cycle(rate=release * ptrf * paused,
                   per_cycle=[move(1, paused, polymerase), form(1, terminator), form(1, precursor)],
                   publish_extent=True)


sites = cell.stock(nucleus, "available_ttf1_rdna_terminators", U)
paused = cell.stock(nucleus, "ttf1_paused_pol_i", U)
parts: tuple[Component, ...] = (
    TerminatorPause(elongating=productive, terminator=sites, paused=paused,
                    ptrf=factor, polymerase=pol1_free, precursor=extended),
)
start: dict[Stock, Quantity] = {sites: 0 * U, paused: 0 * U}
