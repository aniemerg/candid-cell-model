"""Adhesion pulse. Compare ARF5-dependent beta1 uptake and ARF6-GTP
as EB2 varies at matched MAP4K4. Count occupied EB2 and kinase in
both totals. Each marked IQSEC1 retains one phosphate and leaves the
ARF5 cohort until the end of this pulse. No second GEF supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_arap2 import active, mobile
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_iqsec1 import gef
from runs.contributions.l12_tuba1b import interface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EbTwoDelivery(SkaPairing):
    source = (
        "PMID 25490267 keratinocyte EB2:MAP4K4 association. Assume "
        "one kinase per EB2 dimer with 1/(U T) capture and 0.5/T release."
    )


class AdhesionExchange(Component):
    source = (
        "PMID 25490267 MAP4K4-dependent IQSEC1 phosphorylation in cells "
        "and ARF6 activation. Model one effective transfer, allowing "
        "indirect action. Use growing interfaces as delivery cue at 1 U "
        "half-scale. Assume transient ARF6 specificity, 1/(U² T) marking "
        "and exchange matching ARF5 activation at unit GTP."
    )
    kinase: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    switched: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    write = cycle(rate=transfer * kinase * unmarked * atp * ends / (1 * U + ends),
                  per_cycle=[move(1, unmarked, marked), move(1, atp, adp)], publish_extent=True)
    exchange = cycle(rate=activation * marked * resting * donor,
                     per_cycle=[move(1, resting, switched), move(1, donor, released)], publish_extent=True)


eb2, kinase, pair, marked = states = tuple(cell.stock(cytosol, name, U) for name in
    ("mapre2_dimer", "available_map4k4", "eb2_map4k4", "adhesion_iqsec1_p"))
# Newly supplied MAP4K4 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_map4k4
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as map4k4_location
from runs.nuclear_inventory import cell as map4k4_inventory
from runs.contributions.l09_turnover import Access as map4k4_access
map4k4_unloaded = map4k4_inventory.stock(map4k4_location, "map4k4_unloaded", U)
map4k4_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    EbTwoDelivery(first=eb2, second=kinase, pair=pair),
    AdhesionExchange(kinase=pair, ends=interface, unmarked=gef, marked=marked, resting=mobile,
                     switched=active, atp=atp_c, adp=adp_c, donor=gtp, released=gdp),
    Access(pool=kinase).named("map4k4_access"),
    # MAP4K4 here and HAX1 in l12b_hax1_eb2 both draw on free EB2.
    Access(pool=eb2).named("mapre2_dimer_access"),
    Access(pool=gef).named("unmarked_iqsec1_access"),
    synthesis(map4k4_unloaded, 0 * U / T, source="Optional adhesion MAP4K4 input."),
    degradation(map4k4_unloaded, map4k4_retirement, source="Borrow free IQSEC1 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
start[map4k4_unloaded] = 0 * U
parts = (*parts,
    map4k4_access(pool=map4k4_unloaded).named("bl_map4k4_unloaded_access"),
)
