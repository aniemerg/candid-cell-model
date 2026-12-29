"""Give FAPP2 its second destination: the plasma membrane leaflet.

R-HSA-9845055 has PLEKHA8 (FAPP2, Q96JA3) carry GlcCer to the plasma
membrane. The carrier itself is already in the cell: l11_b4galt6 owns
active FAPP2, its ARF1- and PI4P-dependent capture of GlcCer from the
Golgi cytosolic leaflet of l08_gltp, and its release into the ER lumen,
from where luminal GlcCer feeds B4GALT6 and the LacCer, ganglioside and
B3GNT5 branches. Only the ER destination is modelled there. This module
adds the plasma-membrane leg and lets the two compete for the same
loaded carrier.

The two destinations are genuinely contested in the primary work, and
that is stated rather than hidden: D'Angelo et al., Nature 449:62, 2007
(PMID 17687330) support FAPP2 transfer of GlcCer within the Golgi
towards glycosphingolipid synthesis, which is the route l11_b4galt6
takes, while Halter et al., J Cell Biol 179:101, 2007, argue for a
cytosolic, non-vesicular route that delivers GlcCer to the plasma
membrane, which is the one Reactome asserts for this event. Both legs
draw on one carrier pool, so the model does not have to choose: the
split follows the acceptor supply, and a run can suppress either leg.

Opposing changes. The loaded carrier and, behind it, the Golgi cytosolic
leaflet fall; the plasma-membrane cytosolic leaflet of l08_atp10d rises
and the free carrier returns to the Golgi capture step. What uses the
delivered cargo: GLTP exchanges with that same inner leaflet in
l08_atp10d, ATP10D flips GlcCer the other way at one ATP each, and GBA2
turnover acts on the pooled lipid. What loses it: every molecule
released at the surface is one that does not reach the ER lumen, so
LacCer and everything past it falls at fixed Golgi GlcCer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_orp6 import pm_pi4p
from runs.contributions.l08_atp10d import inner
from runs.contributions.l11_b4galt6 import carrier, loaded


class SurfaceDelivery(Component):
    source = (
        "Q96JA3. PMID 15107860 (Godi et al., Nat Cell Biol 2004) shows "
        "the FAPP PH domain binds PI4P and ARF1 and that FAPP function is "
        "needed for Golgi-to-surface traffic, so make release at the "
        "plasma membrane conditional on PM PI4P, the pool l05_orp6 owns "
        "and exchanges against PS. No affinity for this contact is "
        "published, so borrow the 1 U half-response the cell uses for the "
        "ARF1 term in the same carrier's Golgi capture; it is an assumed "
        "scale, and with PM PI4P at zero this leg is simply off, leaving "
        "the ER route of l11_b4galt6 as it was. Release borrows that "
        "module's 1/T unloading rate, so the two destinations are equally "
        "fast per loaded carrier and the split is set by acceptor supply, "
        "not by a fitted preference. The carrier is returned free: it is "
        "not consumed, and this leg charges no ATP, since the transfer is "
        "driven by the lipid gradient rather than by hydrolysis."
    )
    loaded: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    leaflet: Stock = reads_amount(U)
    pi4p: Stock = reads_amount(U)
    half = parameter(1 * U, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    deliver = cycle(
        rate=release * loaded * pi4p / (half + pi4p),
        per_cycle=[move(1, loaded, leaflet), form(1, free)],
        publish_extent=True,
    )


route = SurfaceDelivery(loaded=loaded, free=carrier, leaflet=inner,
                        pi4p=pm_pi4p).named("l08_plekha8_surface_delivery")
parts: tuple[Component, ...] = (route,)
# No new stock and no new starting amount: the loaded carrier, the free
# carrier and the plasma-membrane cytosolic leaflet are all declared and
# started by their owners (l11_b4galt6 and l08_atp10d), and PM PI4P by
# l05_orp6. The access policy for the loaded carrier is added in
# l11_b4galt6, where the stock is declared, because that pool now has
# two claimants.
# GlcCer accounting is unchanged in form: one lipid leaves the loaded
# carrier and appears in the surface leaflet, which the existing balance
# over Golgi, ER, both surface leaflets and occupied GLTP already counts.
# Illustrative comparison, not a prediction: at fixed Golgi GlcCer vary
# PM PI4P and read surface GlcCer against LacCer. Implemented without
# execution; no run has exercised this.
start: dict[Stock, Quantity] = {}
