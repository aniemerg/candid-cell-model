"""Human-GEM MAR08773. PMID 6284103 purified human liver fructokinase
and aldolase support this alternate fate of SORD product. Compare XYLB
delivery to TKT at matched D-xylulose input. Use only in a coexpressing
cohort, as l08_xylb limits total accessible D-xylulose by XYLB capacity.
One C5 sugar plus ATP yields one C3 phosphate, one C2 aldehyde and ADP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_dcxr import d_xylulose
from runs.contributions.l10_aldob import active as aldob, f1p, tag1p
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_fbp2 import fbp, dhap
from runs.contributions.l10_khk import active as khk, fructose, tagatose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PentoseCleavage(Component):
    source = (
        "P50053 and P05062. Borrow hexose occupancy terms of l10_khk "
        "and l10_aldob for a trace pentose, neglecting reciprocal effects. "
        "Assume 1 mM D-xylulose midpoint at 0.1 mM/U and 1 U X1P "
        "midpoint. Use 1/T turnover and F1P-like reverse scale "
        "1/(U² T) from l10_aldob_return. Buffer protons and Mg."
    )
    kinase: Stock = reads_amount(U)
    aldolase: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    triose: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    fructose: Stock = reads_amount(U)
    epimer: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    tag: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    reverse = parameter(1 / (U * U * T), nonnegative=True)
    _x = sugar / (10 * U)
    _entry = turnover * kinase * atp / (0.5 * U + atp)
    _available = aldolase / (1 + (mono + bis + tag / 5 + ester) / (1 * U))
    trap = cycle(rate=_entry * _x / (1 + _x + fructose / (0.8 * U) + epimer / (1.6 * U)),
                 per_cycle=[move(1, sugar, ester), move(1, atp, adp)], publish_extent=True)
    split = cycle(rate=turnover * _available * ester / (1 * U),
                  per_cycle=[move(1, ester, triose), form(1, aldehyde)], publish_extent=True)
    join = cycle(rate=reverse * _available * triose * aldehyde,
                 per_cycle=[move(1, triose, ester), spend(1, aldehyde)], publish_extent=True)


x1p = cell.stock(cytosol, "d_xylulose_1_phosphate", U)
aldehyde = cell.stock(cytosol, "glycolaldehyde", U)
parts: tuple[Component, ...] = (
    PentoseCleavage(kinase=khk, aldolase=aldob, sugar=d_xylulose, ester=x1p, triose=dhap,
                    aldehyde=aldehyde, atp=atp_c, adp=adp_c, fructose=fructose, epimer=tagatose,
                    mono=f1p, tag=tag1p, bis=fbp),
)
start: dict[Stock, Quantity] = {x1p: 0 * U, aldehyde: 0 * U}
