"""Human-GEM MAR03804, RHEA:11615 and P00367. Use the same
active GLUD1 sites as the NAD branch. Transfer dual specificity
to GLUD2 only in its conditional neural cohort. Shared ammonium,
ADP and carbon substrates. No new enzyme supply or redox shuttle.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_glud2 import active, amination, g
from runs.contributions.l03_p5cs import nadp, nadph


# Assume dilute unsaturated cofactors for both branches. Choose
# half the NAD coefficients for NADP in each direction as a
# sensitivity scale, preserving the assumed unit mass-action ratio.
# ADP enhancement follows the corresponding isoenzyme. At higher
# occupancy competitive cofactor binding would need resolution.
class PhosphateCofactorExchange(amination(0.125 / (U * U * T), 1, include_oxidation=True)):
    source = "GLUD1. Reuse reversible amination with NADP and NADPH. Buffer H+ and water."


class NeuralPhosphateExchange(amination(0.0125 / (U * U * T), 19, include_oxidation=True)):
    source = "GLUD2. Borrow the GLUD1 cofactor ratio and the 5% GLUD2 basal fraction."


inputs = dict(amino=g.glutamate, keto=g.alpha_ketoglutarate, nitrogen=g.ammonium,
              oxidized=nadp, reduced=nadph, adp=g.adp_m)
parts: tuple[Component, ...] = (
    PhosphateCofactorExchange(enzyme=g.active, **inputs),
    NeuralPhosphateExchange(enzyme=active, **inputs),
)
# Net oxidation supplies NADPH to P5CS and GSR. Each reverse
# event returns one NADP+ to IDH2 while retaining one N in glutamate.
start: dict[Stock, Quantity] = {}
