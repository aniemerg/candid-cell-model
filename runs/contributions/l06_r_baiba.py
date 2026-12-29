"""Compare AGXT2 pyruvate demand and alanine supply under matched
thymine input with or without uracil. One C5N2 open chain yields
C4N R-BAIBA plus CO2 and ammonium. Keep matrix S-BAIBA separate.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, flow, form, move, reads_amount
from runs.contributions.l03_agxt2 import baiba
from runs.contributions.l10_dpyd import carbamoyl
from runs.contributions import l12_upb1 as up
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MethylUreidoCleavage(Component):
    source = (
        "Human-GEM MAR04819 Q9UBR1. Borrow l12_upb1 1/T turnover, "
        "0.5 U midpoint and Hill 2 from the unmethylated substrate "
        "(PMID 11508704 recombinant human liver enzyme for exponent). "
        "Give that route priority, using its remaining maximum for "
        "this substrate. Assume net 1/T matrix entry as for beta-alanine "
        "under AGXT2 trapping, carrier unresolved. Buffer water and H+."
    )
    enzyme: Stock = reads_amount(U)
    priority: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    _square = up.route.half * up.route.half
    _residual = up.route.turnover * enzyme * _square / (_square + priority * priority)
    release = cycle(rate=_residual * precursor * precursor / (_square + precursor * precursor),
                    per_cycle=[move(1, precursor, amino), form(1, carbon), form(1, nitrogen)],
                    publish_extent=True)
    deliver = flow(source=amino, target=imported, rate=up.route.entry * amino, publish_total=True)


amino = cell.stock(cytosol, "r_beta_aminoisobutyrate", U)
parts: tuple[Component, ...] = (
    MethylUreidoCleavage(enzyme=up.active, priority=up.substrate, precursor=carbamoyl,
                         carbon=up.gas, nitrogen=up.ammonium, amino=amino, imported=baiba),
)
start: dict[Stock, Quantity] = {amino: 0 * U}
