"""P68363 RHEA:19669. Optional growing interphase microtubule ends.

PMID 34996871 (human tubulin cap structures) and PMID 38609661.
The incoming alpha subunit completes the catalytic interface for the
previous beta subunit's exchangeable GTP. Keep the alpha nucleotide
bound throughout. Assume a TUBA1B-dominated soluble GTP dimer pulse
and disjoint growing ends destined for the KRIT1-accessible cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_krit_tracks import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LatticeMaturation(Component):
    source = (
        "Represent a terminal dimer and at most one unresolved buried "
        "interface per end. Assume addition and reversal at l06_ift74 "
        "scales for unit ends. Hydrolysis over 1 T releases phosphate "
        "and exposes one mature alpha-GTP beta-GDP site, with the new "
        "terminal dimer reusable for further growth. No cap length or "
        "catastrophe rate inferred. Water implicit."
    )
    dimer: Stock = reads_amount(U)
    tip: Stock = reads_amount(U)
    interface: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(interface, capacity=ceiling * interface, grant=proportional)
    addition = parameter(0.5 / (U * T), nonnegative=True)
    reversal = parameter(0.25 / T, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    close = cycle(rate=addition * dimer * tip,
                  per_cycle=[move(1, tip, interface), spend(1, dimer)])
    reopen = cycle(rate=reversal * interface,
                   per_cycle=[move(1, interface, tip), form(1, dimer)])
    hydrolyze = cycle(rate=activity * interface,
                      per_cycle=[move(1, interface, tip), form(1, mature), form(1, pi)],
                      publish_extent=True)


tip = cell.stock(cytosol, "tuba1b_gtp_terminal_dimer", U)
interface = cell.stock(cytosol, "tuba1b_gtp_terminal_pair", U)
route = LatticeMaturation(dimer=soluble, tip=tip, interface=interface, mature=sites, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
# Count two dimers per interface and one per tip. With equal end input
# vary soluble supply and compare KRIT1 capture and IFT74 loading.
start: dict[Stock, Quantity] = {tip: 0 * U, interface: 0 * U}
