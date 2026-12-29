"""P53597 paired with Q96I99, human NCBI Gene 8801, EC 6.2.1.4.

l10_sucla2 owns the ATP-specific form of RHEA:17661. Resolve the
distinct SUCLG1:SUCLG2 heterodimer using GDP instead of ADP in
both directions (Q96I99 RHEA:22120, PMID:40108300). Assume separate assembled cohorts. For a fixed
alpha-subunit comparison redistribute initial capacity and supply
between forms. Share succinyl-CoA, phosphate and free CoA. AK3 and
MTO1 can recycle the GTP product, returning GDP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_mto1 import gdp
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_tmlhe import succinate
from runs.contributions.l10_propionyl import succinyl
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GtpSynthesis(Component):
    source = (
        "Borrow l10_sucla2 CARDIOKIN1 forward approximation for a "
        "matched comparison, including 2.26 U phosphate midpoint. "
        "Assume 0.5 U GDP and 0.25 U succinyl-CoA midpoints and "
        "1/T maximal turnover. Assume symmetric maximal turnover and "
        "0.5 U product binding scales for reversal. Joint occupancy "
        "limits both rates together. No equilibrium calibration."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _forward = (substrate / (0.25 * U + substrate) * gdp / (0.5 * U + gdp)
                * pi / (2.26 * U + pi))
    _reverse = (product / (0.5 * U + product) * free / (0.5 * U + free)
                * gtp / (0.5 * U + gtp))
    _available = turnover * enzyme / (1 + _forward * _reverse)
    ligate = cycle(
        rate=_available * _reverse,
        per_cycle=[spend(1, product), spend(1, free), spend(1, gtp),
                   form(1, substrate), form(1, gdp), form(1, pi)], publish_extent=True,
    )
    convert = cycle(
        rate=_available * _forward,
        per_cycle=[spend(1, substrate), spend(1, gdp), spend(1, pi),
                   form(1, product), form(1, free), form(1, gtp)], publish_extent=True,
    )


active = cell.stock(matrix, "active_suclg1_suclg2", U)
route = GtpSynthesis(enzyme=active, substrate=succinyl, product=succinate, free=coa,
                     gdp=gdp, gtp=gtp, pi=phosphate)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume steady delivery of assembled GDP-specific ligase."),
    degradation(active, 0.05 / T, source="Match 20 T SUCLA2 lifetime without mapping hours."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
