"""The mixed GluN2 receptor every NMDA module in this cell said it left
out: one GluN1:GluN2A dimer joined to one GluN1:GluN2C dimer.

R-HSA-9609776 (Reactome human release 99, in R-HSA-9609736 Assembly and
cell surface presentation of NMDA receptors) is the GRIN1:GRIN2A:GRIN2C
tri-heterotetramer at the endoplasmic reticulum membrane, with GRIN1
Q05586, GRIN2A Q12879 and GRIN2C Q14957. This is a gap the cell names
itself: l08_grin2c says "No mixed GluN2 tetramers", l08_grin2d says "No
mixed 2A/2D tetramers", and l11b_glun2b_assembly says tri-heteromeric
receptors are not resolved. Each existing route builds a receptor from two
copies of one heterodimer. The mixed receptor needs one of each, and both
of those heterodimers already exist here as stocks: `glun12a_pair` from
l03_grin1 and `glun12c_pair` from l08_grin2c.

Free and assembled participants, at the right membrane. Two GluN1, one
GluN2A and one GluN2C per receptor, formed in the ER by joining one
GluN1:GluN2A heterodimer to one GluN1:GluN2C heterodimer. That route
follows from the dimer-of-dimers architecture the GluN1/GluN2B structures
established and that l03_grin1 and l08_grin2c already count, and it is
what makes the mixed receptor a single cross-pairing step rather than a
new assembly line. PMID 7903167 (Sheng, Cummings, Roldan, Jan and Jan,
Neuroreport 1993;4:1087-9) is the original evidence that it happens:
recombinant NMDA receptors composed of three different subunits
preferentially co-assemble. Each ER channel, COPII carrier and Golgi state
holds all four subunits; the COPII state also holds one coat slot,
returned on uncoating.

How this changes local cargo transfer. It makes the two existing
di-heterotetramer routes compete with it and with each other for their own
heterodimers. The GluN2A route spends two GluN1:GluN2A dimers per receptor
and the GluN2C route spends two GluN1:GluN2C dimers; this route spends one
of each, so with both GluN2 subunits present the mixed receptor draws down
both pools at once. Neither dimer pool carried an allocation policy for
more than one demand, so one is added in each owner with this change. The
consequence is visible where it matters: PMID 30056832 (Bhattacharya et
al., Neuron 2018;99:315-28; single-channel recording and subunit-selective
pharmacology) finds that triheteromeric GluN1/GluN2A/GluN2C receptors with
unique single-channel properties are the dominant receptor population in
cerebellar granule cells, so in that cell type the mixed receptor is not a
minor species taking a little from each di-heteromer but the main sink for
both. PMID 30479490 (J Exp Neurosci 2018) reviews those properties. Every
carrier also takes one slot from the shared COPII capacity, so receptor
assembly competes with the rest of the cell's export.

Quantities. Measured and bracketed, not transferred: the open probability.
l03_grin1 gives the GluN2A receptor 2/T opening against 1/T closure, and
l08_grin2c gives the GluN2C receptor a mean open probability of 0.011 from
recombinant NR1/NR2C single-channel patches (PMC2614009). PMID 30056832
reports that the triheteromer's single-channel properties are unique and
lie between those of the two di-heteromers, without a value this scale can
take, so an open probability of 0.1 is assumed here -- about an order of
magnitude on either side of the two bracketing figures -- which with the
common 1/T closure hazard gives opening (0.1/0.9)/T. That number is the
first thing to replace in this file, and no dwell time is implied by it.
Borrowed: the 0.25/(U T) completion of l03_grin1 for the cross-pairing,
its 1 U half-occupancy for each coagonist and one tenth of the Cav1.2
calcium throughput for permeability, and the l11_copii Budding and
post-Golgi dispatch rates. Assumed: that cross-pairing runs at the same
rate as the homomeric completion of either di-heteromer. PMID 7903167
reports preferential co-assembly, which argues for a higher rate, so equal
rates understate the mixed receptor's share and the comparison is
conservative. Limiting cases: the subunit arrangement within the tetramer
is not resolved, and GluN1 splice variants, GluN2A/GluN2C mixtures with
GluN2B or GluN2D, and any difference in Mg block, deactivation or
pharmacology between the mixed and pure receptors are left out; voltage is
held permissive and only the calcium component is followed, as in the
routes this borrows from. Implemented without execution on an illustrative
U,T scale; silent until both heterodimers exist.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l03_grin1 import bath, calcium, glycine, outside
from runs.contributions.l03_grin1 import pair as a_pair
from runs.contributions.l08_grin2c import pair as c_pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell

# Assumed saturated open probability for the mixed receptor, bracketed by the
# GluN2A and GluN2C figures the two di-heteromer routes use. PMID 30056832
# reports unique, intermediate single-channel behaviour without a value for
# this scale. Replace with a measured open probability.
OPEN_PROBABILITY = 0.1


class MixedTetramer(Component):
    source = (
        "R-HSA-9609776 with PMID 7903167, preferential co-assembly of "
        "recombinant NMDA receptors made of three different subunits, "
        "and PMID 30056832 for the triheteromer's unique single-channel "
        "properties and its dominance in cerebellar granule cells. One "
        "GluN1:GluN2A heterodimer joins one GluN1:GluN2C heterodimer, "
        "following the dimer-of-dimers architecture the other routes "
        "count, at the 0.25/(U T) completion l03_grin1 uses for its own "
        "pairing of two identical dimers. Equal rates understate the "
        "preference PMID 7903167 reports, since no factor is given. "
        "Borrow the 1 U coagonist half-occupancy, the 1/T closure "
        "hazard and one tenth of Cav1.2 calcium throughput from the "
        "same routes, with voltage permissive and only the calcium "
        "component followed. Irreversible assembly, as there too."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    shut: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    glycine: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    completion = parameter(0.25 / (U * T), nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    opening = parameter(OPEN_PROBABILITY / (1 - OPEN_PROBABILITY) / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _both = glutamate / (glutamate + 1 * U) * glycine / (glycine + 1 * U)
    assemble = cycle(rate=completion * first * second,
                     per_cycle=[spend(1, first), spend(1, second), form(1, channel)],
                     publish_extent=True)
    gate = flow(source=shut, target=conducting, rate=opening * shut * _both * _both)
    close = flow(source=conducting, target=shut, rate=closure * conducting)
    entry = flow(source=external, target=internal, rate=permeability * conducting * external,
                 publish_total=True)


# Two GluN1, one GluN2A and one GluN2C in every state from the ER channel on.
er, loaded, outbound, golgi, closed, opened = states = tuple(
    cell.stock(cytosol, "glun12a2c_" + name, U)
    for name in ("er", "loaded", "outbound", "golgi", "closed", "open")
)
parts: tuple[Component, ...] = (
    MixedTetramer(first=a_pair, second=c_pair, channel=er, shut=closed, conducting=opened,
                  glutamate=outside, glycine=glycine, external=bath,
                  internal=calcium).named("l11b_glun2a2c_tetramer"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("l11b_glun2a2c_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("l11b_glun2a2c_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
