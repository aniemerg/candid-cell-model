"""At fixed GDP-Rab1B compare GBF1 recruitment with and without
a TRAPPIII pulse. Count occupied complex in both TRAPPIII and Rab1B
totals. GDP leaves before GTP uptake. TRAPPII still uses the separate
unprotected empty state, whose loss enters the Rab balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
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


class SedlinAssembly(SkaPairing):
    source = (
        "P0DI81 PMID 21858081 mammalian co-IP supports TRAPPC2 as "
        "the adaptor for TRAPPC8. Assume one Sedlin docks before C8 "
        "on an incomplete III-specific cohort, with other subunits "
        "already available. Borrow C8 1/(U T) encounter and 0.5/T "
        "escape. TRAPPII already assembled outside this pulse. Include "
        "remainder and every completed III state in Sedlin balance."
    )


class TrappCompletion(SkaPairing):
    source = (
        "Q9Y2L5 PMID 26711178 HEK293A TRAPPC8-dependent ATG9 distribution. "
        "Assume one TRAPPC8 completes a dedicated core plus C11/12/13 "
        "cohort before Rab1 or TBC1D14 engagement. Order unresolved. "
        "Borrow Rab1 encounter 1/(U T) and assume 2 T free residence. "
        "PMID 35579278 EV2 Tab3 hepatocyte medians C8 28600 vs C12 "
        "32600 copies/cell suggest comparable pulse sizes, not active U. "
        "Count C8 in free GEF, empty Rab1 and all TBC1D14-bound GEF states."
    )


sedlin = cell.stock(cytosol, "available_trappc2", U)
partial = cell.stock(cytosol, "trappiii_without_trappc2_c8", U)
c8 = cell.stock(cytosol, "free_trappc8", U)
remainder = cell.stock(cytosol, "trappiii_without_trappc8", U)
gef = cell.stock(cytosol, "early_golgi_active_trappiii", U)
empty = cell.stock(cytosol, "trappiii_nucleotide_free_rab1b", U)
parts: tuple[Component, ...] = (
    RabOneAvailability(pool=inactive),
    EarlyGolgiExchange(gef=gef, resting=inactive, empty=empty, active=rab, gdp=gdp, gtp=gtp),
    SedlinAssembly(first=sedlin, second=partial, pair=remainder),
    Access(pool=remainder).named("trappiii_remainder_access"),
    degradation(remainder, 0.05 / T, source="Borrow complete GEF loss for the C2-containing intermediate."),
    TrappCompletion(first=c8, second=remainder, pair=gef),
    *(component for pool, label in ((c8, 'trappc8'), (sedlin, 'trappc2'), (partial, 'partial_trappiii')) for component in (
        synthesis(pool, 0 * U / T, source="Optional pulse of available assembly partners."),
        degradation(pool, 0.05 / T, source="Borrow free TRAPPIII loss for unassembled forms."),
        Access(pool=pool).named("access_" + label),
    )),
    degradation(gef, 0.05 / T, source=(
        "Borrow TRAPPII 20 T free lifetime. PMID 29449567 Data 2 row "
        "5043 hepatocyte TRAPPC11 78.882 and 83.528 h do not resolve "
        "intact complex loss or hours per T."
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sedlin, partial, c8, remainder, gef, empty)}


