"""MAR08775 RHEA:20002. Follow ALDOB-derived C2 aldehyde with and
without its alternative entry to the matrix. The cytosolic route
forms one NADH and retains both carbons as glycolate, available to
HAO1 if the existing peroxisomal exchange is enabled. No NAD export.

MAR04689 RHEA:19106. Compare cytosolic VGAT substrate supply during
a free 4-aminobutanal pulse at matched glycolaldehyde. Preserve one C4
and one nitrogen per GABA formed. Keep matrix ALDH2 and external AOC1
products separate. No pyrroline opening or transport inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_taut import inside
from runs.contributions.l10_aldh9a1 import active, tmabal, apal, reaction
from runs.contributions.l10_grhpr import alcohol
from runs.contributions.l10_xylulose1p import aldehyde
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CytosolicGlycolate(Component):
    source = (
        "Use the Human-GEM P49189 alternative as a conditional tracer "
        "model. PMC6487263 supports broad human ALDH9A1 specificity, "
        "not a measured glycolaldehyde rate. Use capacity left after "
        "TMABAL and APAL, neglect tracer displacement, and borrow APAL "
        "0.2 relative turnover and 0.5 U midpoint as replaceable proxies. "
        "PMC6487263 cites native human apparent Km 13 µM ABAL and "
        "5 µM TMABAL. Apply the 13:5 ratio to the assumed TMABAL "
        "midpoint. Borrow equal turnover with TMABAL. Restrict joint "
        "tracer loading to negligible displacement of primary substrates. "
        "Retain ALDH9A1 turnover without converting hepatocyte hours. "
        "Buffer water and H+."
    )
    enzyme: Stock = reads_amount(U)
    primary: Stock = reads_amount(U)
    secondary: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    gaba: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    relative = parameter(0.2, nonnegative=True)
    midpoint = parameter(0.5 * U, within=(0.001, 1000))
    _free = enzyme * reaction.half / (reaction.half + primary + secondary)
    _glycol = substrate / midpoint
    _abal = amino / ((13 / 5) * reaction.half)
    _capacity = reaction.activity * _free * oxidized / (1 + _glycol + _abal)
    amino_oxidation = cycle(
        rate=_capacity * _abal,
        per_cycle=[move(1, amino, gaba), move(1, oxidized, reduced)], publish_extent=True,
    )
    oxidation = cycle(
        rate=relative * _capacity * _glycol,
        per_cycle=[move(1, substrate, acid), move(1, oxidized, reduced)], publish_extent=True,
    )


abal = cell.stock(cytosol, "4_aminobutanal", U)
parts: tuple[Component, ...] = (
    CytosolicGlycolate(enzyme=active, primary=tmabal, secondary=apal, substrate=aldehyde,
                       acid=alcohol, oxidized=nad, reduced=nadh, amino=abal, gaba=inside),
)
start: dict[Stock, Quantity] = {abal: 0 * U}
