"""Human-GEM 2.2.0 MAR04109 Q8TD30 RHEA:19456. Add the
reverse limb of l01_nit2.transaminase. Keep the same mitochondrial
PLP sites and turnover. Tewari et al., An Equilibrium and Calorimetric
Study of Some Transamination Reactions (1998), studied the equilibrium
at 298.15 K. Matrix activities and ionic conditions unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_nit2 import gpt2, pyruvate, glutamate, ala, alpha_ketoglutarate
from runs.contributions.l03_gpt import AlanineRegeneration


class MatrixRegeneration(AlanineRegeneration):
    source = (
        "Assume the ALT1 equal-coefficient reference and dilute "
        "matrix substrates. Match existing forward GPT2 coefficient "
        "0.5/(U squared T). Compare gross demands before allocation."
    )


route = MatrixRegeneration(enzyme=gpt2, pyr=pyruvate, glu=glutamate, ala=ala,
                           oxo=alpha_ketoglutarate, activity=0.5 / (U * U * T))
# Raise glutamate at fixed pyruvate. Follow AARS2 loading and
# TMLHE turnover. Net alanine and C5 ketoacid gains each equal
# this extent minus l01_nit2 forward transfer.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
