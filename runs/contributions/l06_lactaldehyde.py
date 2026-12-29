"""Human-GEM 2.2.0 MAR03855 (CC BY 4.0). Select L-lactaldehyde
and the matching L-diol. Compare lactate delivery and NADPH use
as ADH1B varies. Each reduction returns all three carbons and
oxidizes one NADPH. A complete loop through ADH1B transfers one
reducing equivalent to NAD+ without net diol formation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_akr1b1 import AldoseReduction, enzyme, nadph, nadp
from runs.contributions.l10_lactaldehyde import intermediate, diol


class LactaldehydeReduction(AldoseReduction):
    source = (
        "P15121, PMID 1537826 human aldose reductase C3 carbonyl "
        "activity. Select the MAR03855 substrate with stereochemistry "
        "matching l10_lactaldehyde. Assume unit substrate midpoint "
        "and 1/(U T) dilute NADPH coefficient as for glucose. "
        "Use only at low combined occupancy. Protons buffered."
    )


parts: tuple[Component, ...] = (
    LactaldehydeReduction(enzyme=enzyme, substrate=intermediate, product=diol,
                          donor=nadph, spent=nadp, half=1 * U),
)
start: dict[Stock, Quantity] = {}
