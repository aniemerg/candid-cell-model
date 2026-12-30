"""Compare TTLL8 glycylation and TTLL6 elongation at matched alpha
tail, ATP and glutamate amounts. Bound substrate is unmodified and
retains one TTLL5. Product joins the existing CCP5-sensitive pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_ttll1 import bare, marked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class AlphaInitiation(Component):
    source = (
        "Q6EMB2 RHEA:60144. Select alpha-tail initiation by similarity "
        "as annotated in UniProt. Resolve reversible enzyme docking "
        "before chemistry so ATP shortage can retain acceptor sites. "
        "Assume 1 T unit-input docking and escape and borrow TTLL1 "
        "unit-input transfer time on the enzyme complex. Proton buffered. "
        "Two unit hazards for allocation. No extra removal or elongation."
    )
    enzyme: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    branch: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    exits = share(bound, capacity=ceiling * bound, grant=proportional)
    dock = cycle(rate=capture * enzyme * tail,
                 per_cycle=[move(1, tail, bound), spend(1, enzyme)])
    leave = cycle(rate=release * bound,
                  per_cycle=[move(1, bound, tail), form(1, enzyme)])
    initiate = cycle(rate=transfer * bound * glu * atp,
                     per_cycle=[move(1, bound, branch), form(1, enzyme), spend(1, glu),
                                move(1, atp, adp), form(1, pi)], publish_extent=True)


enzyme = cell.stock(cytosol, "active_ttll5", U)
bound = cell.stock(cytosol, "ttll5_alpha_tubulin", U)
# Newly supplied TTLL5 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_ttll5
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as ttll5_location
from runs.nuclear_inventory import cell as ttll5_inventory
from runs.contributions.l09_turnover import Access as ttll5_access
ttll5_unloaded = ttll5_inventory.stock(ttll5_location, "ttll5_unloaded", U)
ttll5_retirement = 0.05 / T

# TTLL5 (UniProt Q6EMB2, RHEA:60144) supplies the cytosol pool read by AlphaInitiation.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "TTLL5", ttll5_unloaded, 0 * U / T,
    source='Optional active cytosolic TTLL5 pulse.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    AlphaInitiation(enzyme=enzyme, tail=bare, bound=bound, branch=marked,
                    glu=glutamate, atp=atp_c, adp=adp_c, pi=phosphate_c),
    *expression_birth.parts,
    degradation(ttll5_unloaded, ttll5_retirement, source="Borrow TTLL1 20 T lifetime before docking."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, bound: 0 * U}
start.update(expression_birth.start)
start[ttll5_unloaded] = 0 * U
parts = (*parts,
    ttll5_access(pool=ttll5_unloaded).named("bl_ttll5_unloaded_access"),
)
