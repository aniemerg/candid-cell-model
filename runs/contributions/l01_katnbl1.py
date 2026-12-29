"""Q9H079 with O75449. PMID 26929214: KATNBL1 binds the catalytic
katanin chains KATNA1 and KATNAL1 through its con80-like region.
KATNB1 competes for the same chains with higher affinity. KATNBL1
is nuclear in interphase and at spindle poles in mitosis, and
changes severing in vitro in a concentration-dependent way.

l12_katnb1 pairs free p60 with p80 and omits KATNBL1. Add KATNBL1
as a weaker alternative partner of free KATNA1. A held chain
cannot pair with p80, so fewer decorated rings form and less
lattice extraction and IFT74 substrate follow. It is also out of
reach of KLHL42 tagging while held, an assumption. Released chains
return to the same free pool, so p80 wins at equal supply.

Nuclear KATNBL1 does not meet cytoplasmic p60 in interphase. Supply
the mobile pool only after envelope breakdown. The route is off at
zero supply. At fixed p60 and p80 vary KATNBL1 and compare pairs,
rings, gaps and tagged p60. The held state counts one KATNA1 and
one KATNBL1. KATNAL1 binding and any severing by the held pair are
not resolved. PMID 35579278 EV2 Table 3 row 2604, 1.3e5 hepatocyte
KATNA1 copies, does not identify free mitotic p60 and sets no U.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_katnb1 import first
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlternativeRegulator(Component):
    source = (
        "PMID 26929214 competition places KATNB1 above KATNBL1 in "
        "affinity without a reported constant. Assumed: the same "
        "1/(U T) encounter as the p80 pair and a fourfold faster "
        "2/T escape. Replace when a measured ratio is available."
    )
    regulator: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(2 / T, nonnegative=True)
    bind = cycle(rate=association * regulator * chain,
                 per_cycle=[spend(1, regulator), spend(1, chain), form(1, held)],
                 publish_extent=True)
    leave = cycle(rate=release * held,
                  per_cycle=[spend(1, held), form(1, regulator), form(1, chain)])


mobile = cell.stock(cytosol, "mitotic_free_katnbl1", U)
held = cell.stock(cytosol, "katna1_katnbl1", U)
parts: tuple[Component, ...] = (
    AlternativeRegulator(regulator=mobile, chain=first, held=held).named("l01_katnbl1_katna1_hold"),
    Access(pool=mobile).named("l01_mitotic_katnbl1_access"),
    synthesis(mobile, 0 * U / T, source="Optional release from the nucleus at envelope breakdown."),
    degradation(mobile, 0.05 / T, source="Borrow the free p80 20 T lifetime of l12_katnb1."),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, held: 0 * U}
