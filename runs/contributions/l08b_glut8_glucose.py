"""The GLUT8 cohort that admits trehalose also admits glucose.

Reactome R-HSA-429094 "SLC2A6,8,10,12 transport Glc from extracellular
region to cytosol" (human release 99, Cellular hexose transport) names four
catalysts. One of them, SLC2A12, already has its glucose leg in l08_glut12.
SLC2A8 has a surface cohort in l09_glut8_trehalose, built for dietary
trehalose and the AMPK and ULK1 response it drives, and that module carries
nothing but trehalose on it. This adds the glucose leg to that same cohort.
SLC2A6 and SLC2A10 have no cohort anywhere in the cell, so they are left out
rather than set to zero; each needs its own surface pool, supply and loss,
which belong with a module for that gene, not here.

Measured: the event's reference PMID 10821868 (Ibberson et al., J Biol Chem
2000, the GLUTX1/SLC2A8 characterisation in Xenopus oocytes) reports a
high-affinity hexose transport activity, with a 2-deoxyglucose half-point
near 2 mM. That is the number this leg would use, and it is close to the
1.32 U zero-trans half-saturation the ConstitutiveGlucose component of
l08_glut1 carries at the 1 mM/U scale these transporter modules use, so the
component is instantiated unchanged rather than reparameterised for a
difference that the oocyte deoxyglucose figure does not resolve against an
erythrocyte zero-trans glucose figure. The substrate differs between the two
measurements, which is why this is a borrowed half-point and not a measured
GLUT8 glucose Km. The component also carries no allocation policy, so
instantiating it adds no second policy to any stock.

Context the surface cohort absorbs. GLUT8 is predominantly intracellular at
steady state and reaches the plasma membrane only under particular
conditions; l09_glut8_trehalose declares a surface cohort and starts it from
its own supply, and nothing here changes that. So this leg is conditional on
that cohort in exactly the way the trehalose leg is, and the two sugars now
compete for one surface amount, which is read and retained by both.

What changes and what another component sees. Extracellular glucose falls
and cytosolic glucose rises, on the shared pools l08_trarg1 declares, whose
single policies stay there; the delivered sugar is what hexokinase and the
glycolytic route take, and the same cohort's trehalose leg still feeds the
AMPK and ULK1 branch of l09_glut8_trehalose. Because the route is symmetric
and gradient-driven, a cytosol loaded by GLUT1, GLUT3 or SGLT1 also leaves
through this cohort, so GLUT8 abundance now has a glucose consequence that
the autophagy comparison in that module can be read against.

Assumed, as in l08_glut1: equal accessible volumes, symmetric kinetics with
no exchange acceleration or asymmetry, net downhill transfer only, and 1/T
maximal turnover per surface transporter equivalent. No stock is declared
here.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_glut1 import ConstitutiveGlucose
from runs.contributions.l08_trarg1 import glucose, outside
from runs.contributions.l09_glut8_trehalose import carrier

route = ConstitutiveGlucose(carrier=carrier, outside=outside, inside=glucose).named(
    "l08b_glut8_glucose_exchange"
)
# The carrier is read and retained and both sugar pools keep the policies
# l08_trarg1 gives them, so this leg adds no declaration, starting amount
# or policy of its own.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
