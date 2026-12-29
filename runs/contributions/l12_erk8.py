"""PMID 16336213. Purified PTP1B removes ERK8 Tyr177 phosphate
with only 15–20% loss of activity. Interpret l09_ulk.mapk15 as the
pThr175/pTyr177 pool. Assume cytosolic access at ER contacts and
use 82.5% as residual potency of pThr175 alone for the hypothesized
ULK1 facilitation. This transfer from in vitro kinase activity to
the PMC6187625 association is unmeasured. No direct ULK1 mark by ERK8.

At equal dual-marked pulse compare AMPK release and Beclin priming.
One Tyr phosphate returned per conversion. Count both forms before
turnover. Both productive paths release AMPK and AMP once per docked
complex. No second baseline or independent saturated gain.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l09_ulk as ulk
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_ptpn1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ResidualErk8(Component):
    source = __doc__
    phosphatase: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    # Borrow ER contact turnover from l11_ptpn1, water implicit.
    limit = parameter(2 / T, nonnegative=True)
    access = share(dual, capacity=limit * dual, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    erase = cycle(rate=activity * phosphatase * dual, per_cycle=[move(1, dual, single), form(1, pi)],
                  publish_extent=True)
    # Add exactly f(dual + residual*single) - f(dual) to the shared
    # Michaelis gain, using the l09_ulk unit scales for both forms.
    residual = parameter(0.825, within=(0, 1))
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / (U * T), nonnegative=True)
    _extra = half * residual * single / ((half + dual) * (half + dual + residual * single))
    assist = cycle(rate=turnover * docked * atp * _extra, publish_extent=True,
                   per_cycle=[move(1, docked, activated), move(1, atp, adp), form(1, regulator), form(1, signal)])


single = cell.stock(cytosol, "mapk15_pthr175_only", U)
parts: tuple[Component, ...] = (
    ResidualErk8(phosphatase=active, dual=ulk.mapk15, single=single, pi=phosphate_c,
                 docked=ulk.docked, activated=ulk.kinase, regulator=ulk.ampk, signal=ulk.amp,
                 atp=atp_c, adp=adp_c),
    degradation(single, 0.1 / T, source="Same synthetic 10 T lifetime as dual-marked MAPK15."),
)
start: dict[Stock, Quantity] = {single: 0 * U}
