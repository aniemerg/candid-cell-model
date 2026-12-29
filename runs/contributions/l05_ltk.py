"""P29376. Centonze et al., J Cell Biol 2019, LTK is an ER-resident
receptor tyrosine kinase that regulates secretion. Select the ER
cohort and model SEC12 Tyr10 phosphorylation as increasing effective
SAR1 exchange, including local recruitment. Assume a twofold gain
for each paralog. No measured paralog preference or catalytic ratio.
The original SEC12 pool continues to drive basal exchange only while
unmodified. Buffer Mg, protons and water.

Vary active LTK at fixed SEC12 supply and compare PCSK9 or apoB48
loading. Count both forms for SEC12 turnover, one ATP per phosphate,
one GTP for each GDP displaced. COPII uncoating owns GTP hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l11_sar1a as a, l11_sar1b as b
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Sec12Switch(Component):
    source = "Assume one mark/T at unit kinase and donor. Lump background phosphatases into 2 T mean residence."
    kinase: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reversal = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * basal * donor,
                 per_cycle=[move(1, basal, marked), move(1, donor, spent)], publish_extent=True)
    reset = cycle(rate=reversal * marked, per_cycle=[move(1, marked, basal), form(1, pi)])


class EnhancedExchange(Component):
    source = __doc__
    gef: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    activity = parameter(2 / (U * U * T), nonnegative=True)
    exchange = cycle(rate=activity * gef * resting * gtp,
                     per_cycle=[move(1, resting, loaded), move(1, gtp, gdp)], publish_extent=True)


active = cell.stock(cytosol, "er_active_ltk", U)
marked = cell.stock(cytosol, "er_sec12_py10", U)
parts: tuple[Component, ...] = (
    Sec12Switch(kinase=active, basal=b.gef, marked=marked, donor=atp_c, spent=adp_c, pi=b.phosphate_c),
    Access(pool=b.gef).named("basal_sec12_access"),
    Access(pool=marked).named("marked_sec12_access"),
    *(EnhancedExchange(gef=marked, resting=s.resting, loaded=s.active, gtp=b.gtp, gdp=b.gdp).named(name)
      for s, name in ((a, "py10_sar1a"), (b, "py10_sar1b"))),
    synthesis(active, 0 * U / T, source="Conditional ER LTK input."),
    *(degradation(s, 0.1 / T, source="Borrow basal SEC12 residence. Retired mark exits with protein.")
      for s in (active, marked)),
)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U}
