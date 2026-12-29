"""MAR06674. ALDH1A1 oxidation already retains the 13-cis isomer.
No evidence assumed for NADH reduction of the acid. Instead compare
acid delivery with and without NADPH-dependent aldehyde recovery at
matched RDH5 substrate. Count one C20 group and one NADP(H) per turn.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l10_rdh5 import cis13, alcohol
from runs.contributions.l11_rdh11 import RetinalReduction, enzyme, nadph, nadp


class Cis13Recovery(RetinalReduction):
    source = (
        "Q8TC12 PMID 12036956 human microsomal RDH11. Scale the "
        "all-trans 1/(U T) dilute coefficient by 13-cis/trans Vmax "
        "over Km (nmol/min/mg and micromolar). Inherit NADPH response "
        "and reductive window, low combined aldehyde occupancy and "
        "buffered protons. Assume rapid access to RDH5 retinoids."
    )


parts: tuple[Component, ...] = (
    Cis13Recovery(enzyme=enzyme, aldehyde=cis13, alcohol=alcohol, donor=nadph,
                  released=nadp, activity=((7 / 0.62) / (18 / 0.5)) / (U * T)),
)
start: dict[Stock, Quantity] = {}
