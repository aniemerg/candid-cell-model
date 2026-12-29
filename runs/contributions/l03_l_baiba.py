"""Resolve the stereochemical conflict in Human-GEM MAR03792.
Its title specifies S, the equation D. Select the L (S) valine
branch for ABAT per doi:10.3390/nu11030524 refs 37-39. Retain
R-BAIBA on AGXT2 only. l03_aldh6a1 lumps carbonyl stereoisomers.
Set available fraction to one only for an isolated L-valine input.
Mixed enantiomer supply needs separate aldehyde tracking.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_abat import plp, pmp
from runs.contributions.l03_aldh6a1 import aldehyde
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ValineBranch(Component):
    source = (
        "Use existing PLP/PMP sites, glutamate capture in l03_abat_reverse "
        "and oxoglutarate acceptance in l01_abat. Borrow beta-alanine "
        "0.5/(U T) encounter scale in both directions."
    )
    plp: Stock = reads_amount(U)
    pmp: Stock = reads_amount(U)
    carbonyl: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    available = parameter(0.0, within=(0, 1))
    k = parameter(0.5 / (U * T), nonnegative=True)
    donate = cycle(rate=k * pmp * available * carbonyl,
                   per_cycle=[move(1, pmp, plp), move(1, carbonyl, amino)], publish_extent=True)
    restore = cycle(rate=k * plp * amino,
                    per_cycle=[move(1, plp, pmp), move(1, amino, carbonyl)], publish_extent=True)


amino = cell.stock(matrix, "s_beta_aminoisobutyrate", U)
route = ValineBranch(plp=plp, pmp=pmp, carbonyl=aldehyde, amino=amino)
parts: tuple[Component, ...] = (route,)
# At fixed HIBADH flux, each net L-BAIBA retains one C4 away from
# ALDH6A1 and one amino group otherwise available to oxoglutarate.
start: dict[Stock, Quantity] = {amino: 0 * U}
