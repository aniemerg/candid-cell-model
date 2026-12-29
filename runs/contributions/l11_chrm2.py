"""Vary M2 at matched acetylcholine and Go. Set the generic Go
receptor drive to zero to isolate M2. Compare M1 occupancy and
GIRK recruitment. Count one acetylcholine per occupied receptor,
one GDP in each trimer, one beta-gamma per released alpha-GTP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_gnao1 as go
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_chrne import ligand
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class M2Exchange(Component):
    source = (
        "P08172 PMID 36690613 acetylcholine-bound M2, Gi/o coupling. "
        "Select available Go for a neural pulse. Borrow M1 unit binding "
        "and 1 T dwell. At 1 U occupied receptor match the existing "
        "Go drive with 1 T exchange at unit GTP. Pool alpha rearrangement "
        "and beta-gamma exposure. Retain occupied receptor."
    )
    ach: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    engage = cycle(rate=binding * ach * free, per_cycle=[spend(1, ach), move(1, free, bound)])
    release = cycle(rate=off * bound, per_cycle=[form(1, ach), move(1, bound, free)])
    signal = cycle(rate=activity * bound * trimer * gtp,
                   per_cycle=[move(1, trimer, alpha), form(1, partner), move(1, gtp, gdp)],
                   publish_extent=True)


free = cell.stock(cytosol, "surface_chrm2", U)
bound = cell.stock(cytosol, "ach_chrm2", U)
parts: tuple[Component, ...] = (
    M2Exchange(ach=ligand, free=free, bound=bound, trimer=go.trimer, alpha=go.active,
               partner=go.partner, gtp=go.gtp, gdp=go.gdp),
    Access(pool=go.trimer).named("go_trimer_access"),
    Access(pool=free).named("chrm2_access"),
    synthesis(free, 0 * U / T, source="Optional M2 pulse without replacement."),
    degradation(free, 0.05 / T, source="Borrow free Go 20 T lifetime. Protect occupied M2."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
