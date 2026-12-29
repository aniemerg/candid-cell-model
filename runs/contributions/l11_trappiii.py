"""At fixed GDP-Rab1B compare GBF1 recruitment with and without
a TRAPPIII pulse. Count occupied complex in both TRAPPIII and Rab1B
totals. GDP leaves before GTP uptake. TRAPPII still uses the separate
unprotected empty state, whose loss enters the Rab balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_dennd5a import RabThirtyNineExchange
from runs.contributions.l11_rab1b import inactive, rab
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EarlyGolgiExchange(RabThirtyNineExchange):
    source = (
        "R-HSA-8877475. Metazoan TRAPPIII architecture and Rab1 "
        "activation doi:10.15252/embj.2020107608. Extend to human "
        "Rab1B at the early Golgi after GDI release. One assembled "
        "TRAPPIII includes core and TRAPPC8/11/12/13. Hold it until "
        "GTP capture. Assume the same unit encounter rates as Rab1B "
        "renewal and cap competing GDP access at 2 pools/T. PMID "
        "35579278 EV2 Tab3 hepatocyte TRAPPC11 and 12 medians "
        "35100 and 32600 copies/cell constrain one-each assembly "
        "but do not resolve localized active fraction or U."
    )


class RabOneAvailability(Component):
    source = "Two overlapping exchange routes at the nominal unit encounter rate."
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    available = share(pool,
                      capacity=ceiling * pool, grant=proportional)


gef = cell.stock(cytosol, "early_golgi_active_trappiii", U)
empty = cell.stock(cytosol, "trappiii_nucleotide_free_rab1b", U)
parts: tuple[Component, ...] = (
    RabOneAvailability(pool=inactive),
    EarlyGolgiExchange(gef=gef, resting=inactive, empty=empty, active=rab, gdp=gdp, gtp=gtp),
    synthesis(gef, 0 * U / T, source="Optional preassembled TRAPPIII pulse."),
    degradation(gef, 0.05 / T, source=(
        "Borrow TRAPPII 20 T free lifetime. PMID 29449567 Data 2 row "
        "5043 hepatocyte TRAPPC11 78.882 and 83.528 h do not resolve "
        "intact complex loss or hours per T."
    )),
)
start: dict[Stock, Quantity] = {gef: 0 * U, empty: 0 * U}
