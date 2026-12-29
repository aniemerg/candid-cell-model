"""GLUT3 carries its own substrate, D-glucose, not only galactose and DHA.

Reactome R-HSA-8981564 "GLUT3 (SLC2A3) tetramer transports Glc from
extracellular region to cytosol" (human release 99, Cellular hexose
transport). The cell has the carrier but never had this leg. l08_glut3
declares the surface GLUT3 cohort and says in its own first lines that it
carries a finite D-galactose pulse, with the deoxyglucose result set aside
as a different solute; l08b_glut3_dha then adds dehydroascorbate on the same
carrier and uses glucose only as a competitive inhibitor of that leg, not as
cargo. So glucose, the transporter's principal physiological substrate,
moved on GLUT1, GLUT2 and GLUT14 but not on GLUT3.

What changes and what another component sees. Extracellular glucose falls
and cytosolic glucose rises, on the same two pools l08_trarg1 declares and
l08_glut1 already uses, with their single allocation policies there; the
delivered sugar is what hexokinase and the glycolytic route downstream of
that pool take. Because the route is symmetric and gradient-driven, a
cytosol loaded by GLUT1 or by SGLT1 also leaves through GLUT3, so adding
this leg couples the GLUT3 cohort to the same balance. It is conditional on
the cohort: l08_glut3 starts its surface pool empty and supplies it by
optional pulse, so nothing moves unless that comparison is run. On the same
carrier, galactose, dehydroascorbate and now glucose all read the one
surface amount, which is the competition the DHA module already describes.

Borrowed, and the one number to replace. The transport form and both rate
constants are the ConstitutiveGlucose component of l08_glut1 (human
erythrocyte D-glucose zero-trans influx, with its 1.32 U half-saturation and
1/T maximal turnover per surface transporter equivalent). GLUT3 is the
higher-affinity transporter of the pair, so its own half-saturation is lower
than GLUT1's, and l08_glut3 notes the 1.4 mM deoxyglucose figure that is
often quoted for it while declining to use it for a different solute. Using
GLUT1's half-point here is the same choice l08b_glut3_dha made explicitly for
its glucose inhibition term, and it is kept for consistency between the two
legs on this carrier rather than because it is measured for GLUT3; a
GLUT3-specific zero-trans glucose Km would replace the parameter without
changing the flows. The component is instantiated rather than rewritten
because it carries no allocation policy of its own, so no stock gains a
second one.

Assumed, as in l08_glut1: equal accessible volumes, symmetric kinetics with
no exchange acceleration or asymmetry, and net downhill transfer only, so
stock allocation cannot reverse the flux. No new stock is declared here.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_glut1 import ConstitutiveGlucose
from runs.contributions.l08_glut3 import carrier
from runs.contributions.l08_trarg1 import glucose, outside

route = ConstitutiveGlucose(carrier=carrier, outside=outside, inside=glucose).named(
    "l08b_glut3_glucose_exchange"
)
# The carrier is read and retained, and both sugar pools keep the single
# policies l08_trarg1 gives them, so this leg adds no declaration, no
# starting amount and no policy.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
