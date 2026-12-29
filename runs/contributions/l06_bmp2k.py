"""At matched AAK1 vary cytosolic pit-competent BMP2K. Follow
amphiphysin recruitment and competition for EGFR cargo capture.
Each docked state retains an intact EPN3 pit and one kinase.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_aak1 import competent, marked, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Bmp2kDock(Component):
    source = (
        "Q9NSY1 PMID 34480404 AP-2 phosphorylation and C-terminal "
        "interaction in clathrin-coated pits. Select the pit-localizing "
        "cohort only. Resolve one Thr156 transfer as for AAK1 with "
        "assumed 1 T unit encounters, 2 T escape and 1/T turnover at "
        "unit ATP. Release complete marked pits to existing scission."
    )
    free: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U*T), nonnegative=True)
    dock = cycle(rate=bind * free * pit, per_cycle=[move(1, pit, bound), spend(1, free)])
    leave = cycle(rate=off * bound, per_cycle=[move(1, bound, pit), form(1, free)])
    mark = cycle(rate=activity * bound * atp,
                 per_cycle=[move(1, bound, marked), form(1, free), move(1, atp, adp)], publish_extent=True)


free = cell.stock(cytosol, "pit_available_bmp2k", U)
bound = cell.stock(cytosol, "epn3_ap2_bmp2k", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("bmp2k_access"),
    Access(pool=bound).named("bmp2k_pit_access"),
    synthesis(free, 0 * U/T, source="Optional extended C-terminal BMP2K delivery."),
    degradation(free, 0.05/T, source="Borrow free AAK1 lifetime of 20 T."),
    Bmp2kDock(free=free, pit=competent, bound=bound, marked=marked, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
