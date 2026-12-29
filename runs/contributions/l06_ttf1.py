"""An optional cohort of TTF1-loaded rDNA termini draws from the
existing productive Pol I allocation. The implicit-terminator channel
in l04_cavin1 competes for nuclear PTRF. Count polymerase and nascent
RNA in the paused state, then one extended 47S per release to DDX27.

Reactome R-HSA-74993 "PTRF binds the paused RNA Polymerase I complex"
(human release 99, in R-HSA-73863 RNA Polymerase I Transcription
Termination) takes nuclear PTRF and the paused Pol I:45S gene:transcript
ternary complex to a PTRF:paused complex. R-HSA-74994 is the pause that
`arrest` already models and R-HSA-74992 "Dissociation of PTRF:RNA
Polymerase I:pre-rRNA complex" is the release that follows the binding.
That binding was folded into the release rate here, which
read PTRF without holding it, so the competition for nuclear PTRF this
file claims against the l04_cavin1 channel did not actually happen: the
TTF1 route could run at any PTRF level without reducing it. The two
steps are now separate, with ptrf_paused_pol_i as the complex of
R-HSA-74982, so one PTRF is withdrawn per paused complex it docks on and
returned at release. PMID 9582279 (Jansa, Mason, Hoffmann-Rohrer and
Grummt, EMBO J 1998), which cloned PTRF and showed it dissociating
paused ternary complexes in mouse templates, is the measurement behind
both steps and reports no affinity or rate; the added residence is
borrowed from the l04_cavin1 bound complex, not measured. The free PTRF
pool in l04_cavin1 gains its allocation policy with its declaration for
this second draw.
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
        "Nuclear PTRF retained, no exchange with caveolae in this pulse. "
        "R-HSA-74993 and R-HSA-74992 separate docking from dissociation: "
        "one PTRF is held per paused complex at the same 1/(U T) "
        "encounter and returned on release, whose 0.5 T residence is "
        "borrowed from the l04_cavin1 bound complex. Neither the "
        "occupancy nor either timing was measured."
    )
    elongating: Stock = reads_amount(U)
    terminator: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    ptrf: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    polymerase: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    arrival = parameter(0.25 / (U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    clearance = parameter(2 / T, nonnegative=True)
    arrest = cycle(rate=arrival * elongating * terminator,
                   per_cycle=[move(1, elongating, paused), spend(1, terminator)])
    dock = cycle(rate=release * ptrf * paused,
                 per_cycle=[move(1, paused, complexed), spend(1, ptrf)], publish_extent=True)
    finish = cycle(rate=clearance * complexed,
                   per_cycle=[move(1, complexed, polymerase), form(1, ptrf),
                              form(1, terminator), form(1, precursor)],
                   publish_extent=True)


sites = cell.stock(nucleus, "available_ttf1_rdna_terminators", U)
paused = cell.stock(nucleus, "ttf1_paused_pol_i", U)
# The PTRF-docked ternary complex of R-HSA-74982. It counts one PTRF,
# one polymerase, the Sal Box site and the nascent transcript, and has a
# single draw, so it carries no allocation policy of its own.
complexed = cell.stock(nucleus, "ptrf_paused_pol_i", U)
parts: tuple[Component, ...] = (
    TerminatorPause(elongating=productive, terminator=sites, paused=paused, ptrf=factor,
                    complexed=complexed, polymerase=pol1_free, precursor=extended),
)
start: dict[Stock, Quantity] = {sites: 0 * U, paused: 0 * U, complexed: 0 * U}
