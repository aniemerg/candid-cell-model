"""Compare DCTD use and dCDP supply to NDP kinase as GTP/GDP
varies. Exchange one phosphate, preserving dCMP+dCDP and GTP+GDP.
l10_ak5 owns the full-length enzyme. Keep its original pairs at
priority and limit this small branch to the unoccupied fraction.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, move, parameter, reads_amount
from runs.contributions import l10_ak5 as ak
from runs.contributions.l10_cmpk1 import dcmp, dcdp
from runs.contributions.l10_cyclase import gtp, gdp


class GuanylateDonation(Component):
    source = (
        "MAR08461 Q9Y6K8. PMID 19647735 human AK5 domain assays "
        "support dCMP phosphorylation with GTP. Assume l10_ak5 "
        "deoxy pair weight 0.1 and unit equilibrium ratio with "
        "buffered Mg. Use only empty-pair weight from its denominator."
    )
    enzyme: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    cdp: Stock = reads_amount(U)
    damp: Stock = reads_amount(U)
    dadp: Stock = reads_amount(U)
    datp: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    high: Stock = reads_amount(U)
    low: Stock = reads_amount(U)
    weight = parameter(0.1, nonnegative=True)
    _base = (1*U + amp + cmp) * (1*U + atp) + adp * (adp + cdp)
    _prior = _base + ak.parts[0].weight * (damp * datp + dadp * dadp)
    _capacity = ak.parts[0].turnover * enzyme * ((1*U)*(1*U)) / _prior
    _scale = _capacity * weight / ((1*U)*(1*U) + weight * (mono * high + di * low))
    charge = cycle(rate=_scale * mono * high,
                   per_cycle=[move(1, mono, di), move(1, high, low)], publish_extent=True)
    recover = cycle(rate=_scale * di * low,
                    per_cycle=[move(1, di, mono), move(1, low, high)], publish_extent=True)


parts: tuple[Component, ...] = (
    GuanylateDonation(enzyme=ak.active, amp=ak.amp, adp=ak.adp_c, atp=ak.atp_c,
                      cmp=ak.cytosolic_cmp, cdp=ak.cdp, damp=ak.damp, dadp=ak.dadp,
                      datp=ak.datp, mono=dcmp, di=dcdp, high=gtp, low=gdp),
)
start: dict[Stock, Quantity] = {}
