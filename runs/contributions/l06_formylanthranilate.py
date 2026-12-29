"""Optional accessible N-formylanthranilate pulse. Compare formate
export at matched AFMID with equal background kynurenine precursor.
Every eight-carbon substrate gives one seven-carbon anthranilate
and one formate. KYNU independently feeds the same aromatic pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, form, parameter, reads_amount
from runs.contributions.l02_afmid import afmid, formate
from runs.contributions.l05_kynu import anthranilate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlternateFormamide(Component):
    source = (
        "Human-GEM 2.2 MAR04219, Q63HM1 model assignment. Substrate "
        "availability and relative human activity uncertain. Assume "
        "l02_afmid dilute coefficient at low combined amide occupancy. "
        "Buffer water and proton. No endogenous production assumed."
    )
    enzyme: Stock = reads_amount(U)
    amide: Stock = reads_amount(U)
    aromatic: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    activity = parameter(1/(U*T), nonnegative=True)
    release = cycle(rate=activity * enzyme * amide,
                    per_cycle=[move(1, amide, aromatic), form(1, carbon)], publish_extent=True)


amide = cell.stock(cytosol, "n_formylanthranilate", U)
parts: tuple[Component, ...] = (
    AlternateFormamide(enzyme=afmid, amide=amide, aromatic=anthranilate, carbon=formate),
)
start: dict[Stock, Quantity] = {amide: 0 * U}
