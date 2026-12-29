"""Optional membrane G alpha o cohort. Active GTP-loaded alpha hydrolyses
its bound nucleotide before returning to the heterotrimer. One beta-gamma
unit becomes accessible per exchange, regardless of physical dissociation.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GoCycle(Component):
    source = (
        "P09471 rows 147317 (ISS), 147356 (IDA), GO:0005834. "
        "PMC2872438 cellular G protein signaling kinetics motivate varying "
        "hydrolysis independently of receptor input. Assume sustained "
        "receptor activity with buffered water and protons. At unit pools "
        "assign one T per exchange or hydrolysis, faster reassociation "
        "to favor trimer restoration. No measured seconds-to-T mapping."
    )
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    receptor_drive = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    binding = parameter(2 / (U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    allocation = share(resting, capacity=ceiling * resting, grant=proportional)
    assemble = cycle(
        rate=binding * resting * partner,
        per_cycle=[spend(1, resting), spend(1, partner), form(1, trimer)],
    )
    exchange = cycle(
        rate=receptor_drive * trimer * donor,
        per_cycle=[move(1, trimer, active), form(1, partner), move(1, donor, released)],
        publish_extent=True,
    )
    reset = cycle(
        rate=hydrolysis * active,
        per_cycle=[move(1, active, resting), form(1, pi)], publish_extent=True,
    )


resting = cell.stock(cytosol, "surface_gnao1_gdp", U)
active = cell.stock(cytosol, "surface_gnao1_gtp", U)
partner = cell.stock(cytosol, "accessible_g_beta_gamma", U)
trimer = cell.stock(cytosol, "surface_go_heterotrimer", U)
signaling = GoCycle(
    resting=resting, active=active, partner=partner, trimer=trimer,
    donor=gtp, released=gdp, pi=phosphate_c,
)
# Only unpaired GDP-bound alpha turns over. Its bound GDP crosses the
# synthesis/loss boundary with it. Trimer + partner conserves beta-gamma.
supply = synthesis(resting, 0 * U / T, source="Optional pulse of GDP-loaded alpha only.")
loss = degradation(resting, 0.05 / T, source="Assume slow free alpha retirement over 20 T.")
parts: tuple[Component, ...] = (
    signaling, supply, loss,
    # The heterotrimer is spent by the background receptor drive here and
    # by the galanin-GALR3 exchange of l12_galr3_girk (PMID 9722565), so
    # its owner carries the one allocation policy for it.
    Access(pool=trimer).named("surface_go_trimer_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (resting, active, partner, trimer)}
