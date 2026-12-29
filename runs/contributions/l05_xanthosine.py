"""Human-GEM MAR04663. Human erythrocyte PNP in
doi:10.1046/j.1432-1033.2002.03097.x acts on xanthosine and
xanthine with pH optimum 5-6. Retain a weak reversible branch
for a near-neutral cytosolic pulse. Omit substrate inhibition
and cross competition in the low purine regime.

At matched XMP diversion through NT5C2 vary ribose 1-phosphate
and compare XDH urate production and guanosine rebuilding. Include
one purine per direction, one pentose shifted between xanthosine
and ribose phosphate and one Pi spent per net cleavage.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_pnp import GuanosineExchange, active, phosphate_c, ribose
from runs.contributions.l10_nt5c2 import xanthosine
from runs.contributions.l10_gda import xanthine


class XanthosineExchange(GuanosineExchange):
    source = (
        "Assume one percent of the guanosine dilute coefficients at "
        "fixed cytosolic pH. Borrow the twofold reverse bias solely "
        "as a reference, without transferring a measured equilibrium."
    )


parts: tuple[Component, ...] = (
    XanthosineExchange(enzyme=active, nucleoside=xanthosine, pi=phosphate_c, base=xanthine,
                       ribose=ribose, forward=0.01 / (U * U * T), reverse=0.02 / (U * U * T)),
)
start: dict[Stock, Quantity] = {}
