"""Compare lattice maturation and soluble tubulin recovery after
equal terminal addition with varying CLASP2. Count two dimers per
protected or exposed interface. A protected pair still yields only
one mature site, one terminal dimer and one released phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_kank1 import tethered
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_tuba1b import interface, tip, sites, route
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InterfaceProtection(Component):
    source = (
        "PMID 29540526, human CLASP2 suppression of catastrophe in "
        "reconstitution. doi:10.7554/eLife.18124 supports KANK-dependent "
        "cortical recruitment. Assume rapid localization with 1 U half-"
        "response and permissive EB proteins. Represent stabilization "
        "by suppressing terminal reversal during occupancy, without "
        "changing l12_tuba1b hydrolysis. No catastrophe frequency "
        "inferred. Borrow KANK capture and residence scales."
    )
    cortex: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    terminal: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(protected, capacity=limit * protected, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * free * exposed * cortex / (1 * U + cortex),
                 per_cycle=[move(1, exposed, protected), spend(1, free)])
    detach = cycle(rate=release * protected, per_cycle=[move(1, protected, exposed), form(1, free)])
    finish = cycle(rate=route.activity * protected,
                   per_cycle=[move(1, protected, terminal), form(1, mature), form(1, pi), form(1, free)],
                   publish_extent=True)


free = cell.stock(cytosol, "available_clasp2", U)
protected = cell.stock(cytosol, "clasp2_terminal_pair", U)
# The free CLASP2 pool gained a second consumer: l02b_clasp2_clip2
# pairs it with CLIP-115 (PMID 11290329, PMID 15631994), so it gets the
# one finite proportional ceiling of its owner and interface protection
# and CLIP binding share it instead of drawing independently.
parts: tuple[Component, ...] = (
    Access(pool=free).named("l01_available_clasp2_access"),
    InterfaceProtection(cortex=tethered, free=free, exposed=interface, protected=protected,
                        terminal=tip, mature=sites, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {free: 0 * U, protected: 0 * U}
