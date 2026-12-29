"""Can persistent NKA occupancy outlast coupling to shared Gq?

R03 P21452 GO:0007209 and GO:0007189. PMC13372656 Fig 2 shows
NKA-bound NK2R with a Gq surrogate. PMID 17371796 resolves a faster
calcium-linked state and a slower dissociating cAMP-linked state.
Use the latter as a conditional sink for Gq availability, without
assuming endocytosis or modeling its alternate signal. Both states
retain ligand at the surface indexed in cytosol as in l09_mrgprx4.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l09_mrgprx4 import active, resting
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeurokininSwitch(Component):
    source = (
        "Assume a stable surface cohort, Gq exchange restricted to the first "
        "state. Borrow MRGPRX4 association, release and exchange. Assume "
        "switching half as fast as release, reversal five times slower than "
        "switching. Lump slow dissociation through return to the first state."
    )
    peptide: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    fast: Stock = reads_amount(U)
    slow: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    switch = parameter(0.5 / T, nonnegative=True)
    reversal = parameter(0.1 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    receptor_access = share(fast, capacity=ceiling * fast, grant=proportional)
    bind = cycle(rate=association * peptide * surface,
                 per_cycle=[spend(1, peptide), spend(1, surface), form(1, fast)])
    unbind = cycle(rate=release * fast,
                   per_cycle=[spend(1, fast), form(1, peptide), form(1, surface)])
    sequester = flow(source=fast, target=slow, rate=switch * fast)
    restore = flow(source=slow, target=fast, rate=reversal * slow)
    exchange = cycle(rate=activation * fast * off * donor,
                     per_cycle=[move(1, off, on), move(1, donor, released)], publish_extent=True)


peptide = cell.stock(cytosol, "outside_neurokinin_a", U)
surface = cell.stock(cytosol, "surface_tacr2", U)
fast = cell.stock(cytosol, "nka_tacr2_fast", U)
slow = cell.stock(cytosol, "nka_tacr2_slow", U)
route = NeurokininSwitch(peptide=peptide, surface=surface, fast=fast, slow=slow,
                         off=resting, on=active, donor=gtp, released=gdp)
# Free TACR2 is also taken by NKB in l05_tac3. One policy, owned here.
parts: tuple[Component, ...] = (route, Access(pool=surface).named("l02_surface_tacr2_access"))
# Conditional receptor with finite excess ligand. Compare shared PLC extent
# with switch off. Add fast + slow to each free pool for its separate total.
start: dict[Stock, Quantity] = {peptide: 0 * U, surface: 0 * U, fast: 0 * U, slow: 0 * U}
