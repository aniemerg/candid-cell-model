"""MAR08775 RHEA:20002. Follow ALDOB-derived C2 aldehyde with and
without its alternative entry to the matrix. The cytosolic route
forms one NADH and retains both carbons as glycolate, available to
HAO1 if the existing peroxisomal exchange is enabled. No NAD export.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_aldh9a1 import active, tmabal, apal, reaction
from runs.contributions.l10_grhpr import alcohol
from runs.contributions.l10_xylulose1p import aldehyde


class CytosolicGlycolate(Component):
    source = (
        "Use the Human-GEM P49189 alternative as a conditional tracer "
        "model. PMC6487263 supports broad human ALDH9A1 specificity, "
        "not a measured glycolaldehyde rate. Use capacity left after "
        "TMABAL and APAL, neglect tracer displacement, and borrow APAL "
        "0.2 relative turnover and 0.5 U midpoint as replaceable proxies. "
        "Retain ALDH9A1 turnover without converting hepatocyte hours. "
        "Buffer water and H+."
    )
    enzyme: Stock = reads_amount(U)
    primary: Stock = reads_amount(U)
    secondary: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    relative = parameter(0.2, nonnegative=True)
    midpoint = parameter(0.5 * U, within=(0.001, 1000))
    _free = enzyme * reaction.half / (reaction.half + primary + secondary)
    oxidation = cycle(
        rate=relative * reaction.activity * _free * oxidized * substrate / (midpoint + substrate),
        per_cycle=[move(1, substrate, acid), move(1, oxidized, reduced)], publish_extent=True,
    )


parts: tuple[Component, ...] = (
    CytosolicGlycolate(enzyme=active, primary=tmabal, secondary=apal, substrate=aldehyde,
                       acid=alcohol, oxidized=nad, reduced=nadh),
)
start: dict[Stock, Quantity] = {}
