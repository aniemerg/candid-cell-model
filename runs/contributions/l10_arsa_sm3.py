"""R-HSA-9840949. The second ARSA substrate, SM3, yields lactosylceramide.

l09_arsa desulfates sulfatide (SM4, galactosylceramide-I3-sulfate) on a
mature lysosomal ARSA cohort. This event is the same enzyme on
lactosylceramide-II3-sulfate (SM3), a distinct lipid whose product is
lactosylceramide rather than galactosylceramide, so it reaches a
different next stage.

Substrate identity, from the event's own references, verified. Both
concern the sulfatides excreted in metachromatic leukodystrophy, the
disease of ARSA loss: PMID 5164093, J Lipid Res 12:434-41, 1971, human
urinary sulfatides in sulfatidosis, and PMID 11350180, Mol Genet Metab
73:30-7, 2001, which characterized those urinary sulfatides by
electrospray ionization tandem mass spectrometry. Accumulation on loss
of the enzyme is the evidence that the lipid is its substrate in cells;
neither paper reports a rate or an affinity for SM3, so none is claimed
here.

Rates, all borrowed or assumed. The maximal turnover, the 1 U
half-response, the one accessible lysosomal cohort and the nonlimiting
saposin B presentation are taken unchanged from l09_arsa so the two
substrates sit on one scale. Equal affinity for SM3 and sulfatide is an
assumption, not a measurement, and is the first thing to replace if a
comparative Km appears.

Competition, and the asymmetry left behind. The site pool is the mature
ARSA that l09_arsa owns, and this branch is written to yield to
sulfatide: its rate carries both substrates in the denominator, so
sulfatide occupancy throttles SM3 turnover. The sulfatide branch in
l09_arsa has no reciprocal term, so with both lipids present the
enzyme's capacity is still counted generously there. That is stated
rather than hidden; the fix belongs to that module's owner, which would
add the SM3 term to its own denominator. Written this way, this branch
cannot overstate SM3 turnover.

What another component sees. The product joins the lysosomal
lactosylceramide pool l09_gla owns, under the allocation policy
l09_ctsa placed on it, so GLB1 with its CTSA-protected partner gets more
substrate for terminal galactose release and the glucosylceramide route
below it follows. The sulfate joins the lysosomal free sulfate pool
l09_ids owns, which the other sulfatases also fill. No SM3 delivery is
modeled: the pool starts at 0 U as an optional pulse, the same
convention l09_arsa uses for its own substrate, and that is an
unspecified input rather than a claim that SM3 is absent. GAL3ST1 in
l02_gal3st1 sulfates galactosylceramide in this cell and could supply
SM3 from lactosylceramide, which is not implemented. Implemented and
parsed only, not exercised.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_arsa import active, substrate as sulfatide
from runs.contributions.l09_gla import laccer
from runs.contributions.l09_ids import sulfate
from runs.nuclear_inventory import cell


class Sm3Desulfation(Component):
    source = (
        "R-HSA-9840949 with PMID 5164093 and PMID 11350180 for substrate "
        "identity. Borrow the 1/T turnover and 1 U half-response of "
        "l09_arsa, assume equal affinity for the two sulfatides, "
        "nonlimiting saposin B presentation and buffered water and "
        "protons. The denominator never falls below 1, so no term "
        "divides by a pool that can empty."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * enzyme * (substrate / half) / (1 + substrate / half + competitor / half),
        per_cycle=[spend(1, substrate), form(1, product), form(1, sulfate)],
        publish_extent=True,
    )


sm3 = cell.stock(lysosome, "lactosylceramide_sulfate", U)
route = Sm3Desulfation(enzyme=active, substrate=sm3, competitor=sulfatide,
                       product=laccer, sulfate=sulfate).named("l10_arsa_sm3_desulfation")
parts: tuple[Component, ...] = (route,)
# No enzyme supply or loss here: l09_arsa owns mature ARSA delivery and
# turnover, and no policy either, since this file owns only the SM3 pool
# and is its single consumer.
# Compare GLB1 extent and free sulfate across an SM3 pulse at matched
# sulfatide, where the two lipids share one enzyme.
start: dict[Stock, Quantity] = {sm3: 0 * U}
