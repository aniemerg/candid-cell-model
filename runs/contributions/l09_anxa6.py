"""P08133. PMID 31664461 reports ANXA6 recruitment of TBC1D15
and Rab7 inactivation in a cholesterol storage model. Test this
interaction alone on permissive late membranes, without inferring
normal lipid flux. Compare FIS1 occupancy and Rab7 nucleotide
partition at matched calcium with or without dysferlin capture.
One annexin and GAP per local site. Hepatocyte 326.132/283.462 h
(PMID 29449567 row 242) cannot calibrate the mobile fraction in T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_tbc1d15 import free, gdp, gtp, phosphate_c
from runs.contributions.l12_dysf import annexin, calcium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AnnexinReset(Component):
    source = (
        "PMID 2138016 supports calcium-dependent lipid contact. "
        "Assume rapid calcium buffering, half occupancy 1 U as for "
        "dysferlin. Pool membrane encounter with GAP capture at "
        "1/(U T), off 0.5/T, hydrolysis 0.5/(U T) as for FIS1. "
        "Water implicit. Preserve closed mobile annexin pulse."
    )
    reader: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    recruit = cycle(rate=on * reader * gap * ca / (1 * U + ca),
                    per_cycle=[move(1, gap, docked), spend(1, reader)])
    release = cycle(rate=off * docked, per_cycle=[move(1, docked, gap), form(1, reader)])
    reset = cycle(rate=activity * docked * loaded,
                  per_cycle=[move(1, loaded, spent), form(1, pi)], publish_extent=True)


local = cell.stock(cytosol, "late_anxa6_tbc1d15", U)
parts: tuple[Component, ...] = (
    AnnexinReset(reader=annexin, ca=calcium, gap=free, docked=local,
                 loaded=gtp, spent=gdp, pi=phosphate_c),
    Access(pool=annexin).named("mobile_anxa6_access"),
    Access(pool=free).named("free_tbc1d15_access"),
)
start: dict[Stock, Quantity] = {local: 0 * U}
