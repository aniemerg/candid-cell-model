"""R-HSA-2162226. The same lysosomal GUSB that trims heparan sulfate
also splits the hyaluronan disaccharide HARE brings in, and L-aspartate
competes with it for the active site.

Reactome has GUSB hydrolyse GlcA-beta1,3-GlcNAc in the lysosome, the
terminal step of hyaluronan degradation, giving free glucuronate and
free N-acetylglucosamine. The enzyme is a tetramer (Oshima et al. 1987,
Proc Natl Acad Sci USA 84:685-9, PMID 3468507, which cloned and
expressed the human cDNA).

What was missing, and what it joins. l01_has1 extrudes HA, counted in
disaccharide equivalents, and l11_stab2 has HARE take it back in, leaving
a lysosomal ha_repeat_tracer pool that nothing consumed: the clearance
route ended at the lysosome door. On the other side l08_arsk already
owns the lysosomal GUSB cohort, with its own delivery and retirement,
using it to trim terminal beta-glucuronate from the heparan sulfate
chain after ARSK uncaps it, and owns the free glucuronate pool that step
fills. And l09_hexb already carries released lysosomal GlcNAc out to the
cytosol, where NAGK phosphorylates it to GlcNAc-6-phosphate. This step
is the join: one internalized HA disaccharide becomes one glucuronate in
the pool l08_arsk owns and one GlcNAc in the pool l09_hexb exports, so
HA clearance now reaches the amino-sugar salvage route instead of
stopping. No new stock is declared and no second GUSB cohort is created.

What limits the step. The internalized HA itself, which exists only as
fast as HARE clears extruded HA and so depends on HAS1 output and on
surface STAB2. The GUSB cohort, which the heparan sulfate branch of
l08_arsk draws on at the same time, so the two glycosaminoglycan routes
now share one enzyme and a chondroitin or heparan load slows hyaluronan
turnover. And lysosomal L-aspartate: Kinney et al. 2001 (Pediatr Res
50:460-6, PMID 11568288) traced the beta-glucuronidase inhibition in
hydrolysed casein to L-aspartic acid and found, with purified enzyme,
that it is a competitive inhibitor. The cell makes lysosomal aspartate
in l02_aga, where aspartylglucosaminidase releases it from the
N-glycosylasparagine linkage, so glycoprotein catabolism in the same
compartment now throttles glycosaminoglycan catabolism through the
active site. The aspartate is read, never consumed.

How that affects the next use of the product. The GlcNAc released here
and the GlcNAc that HEXB releases from neutral chains share one lysosomal
pool and one export, so they compete for the same cytosolic NAGK and ATP
in l09_hexb, and GlcNAc-6-phosphate rises from two sources. The
glucuronate joins the pool the heparan sulfate branch fills, which
nothing in this cell yet consumes, so it is a terminal count rather than
a feed.

Counts. One HA disaccharide equivalent gives one glucuronate and one
GlcNAc. The enzyme is retained. Water and protons are buffered and the
acidic lumen is taken as permissive, as in l08_arsk and l09_hexb.

Boundaries. The alternating exo-degradation of a long HA chain, where
HEXA or HEXB removes GlcNAc from a tetrasaccharide before GUSB reaches
the next glucuronate, is not resolved: the HARE tracer is already counted
in disaccharide equivalents, so this takes the last cut only. The
tetramer is treated as the active species without a separate assembly
step, since l08_arsk supplies the cohort as active enzyme. The same
aspartate inhibition would apply to the heparan sulfate branch; adding
it there is left to that module's owner.

Optional context. Supply STAB2 and HAS1 output and follow lysosomal HA,
free glucuronate, released GlcNAc, cytosolic GlcNAc-6-phosphate and the
heparan sulfate trimming extent, then raise lysosomal aspartate with an
AGA pulse and watch both GUSB routes slow. Implemented from the
equations and parse-checked only. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_aga import asp
from runs.contributions.l08_arsk import gusb, sugar as glucuronate
from runs.contributions.l09_hexb import lumen as released_glcnac
from runs.contributions.l11_stab2 import ha_in


class HyaluronanDisaccharideHydrolysis(Component):
    source = (
        "R-HSA-2162226, GUSB P08236 as the tetramer PMID 3468507 cloned "
        "and expressed. Borrowed: the 1/(U T) cleavage coefficient "
        "l08_arsk sets for the same enzyme on the terminal beta-"
        "glucuronate of heparan sulfate, so the two substrates differ "
        "only by their pools and not by a fitted preference; no turnover "
        "number for the hyaluronan disaccharide is transferred. Measured, "
        "PMID 11568288: L-aspartic acid accounts for most of the "
        "beta-glucuronidase inhibition in hydrolysed casein, and kinetic "
        "studies with purified beta-glucuronidase show the mechanism is "
        "competitive. That work was on the enterohepatic bilirubin "
        "question and reports no inhibition constant, so the term here "
        "carries the mechanism and direction only: a competitive factor "
        "in the low-occupancy limit, which divides the rate by one plus "
        "the inhibitor over its constant. Assumed: a 1 U constant, the "
        "midpoint used for lysosomal metabolites elsewhere in this cell, "
        "and permissive acidity with buffered water and protons. The "
        "divisor is at least one, so it is never zero. Not modeled: "
        "tetramer assembly, the mannose-6-phosphate delivery route, and "
        "the pH dependence of either the enzyme or the inhibition."
    )
    enzyme: Stock = reads_amount(U)
    disaccharide: Stock = reads_amount(U)
    uronate: Stock = reads_amount(U)
    amino_sugar: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    constant = parameter(1 * U, within=(0.001, 1000))
    cleave = cycle(
        rate=cleavage * enzyme * disaccharide / (1 + inhibitor / constant),
        per_cycle=[spend(1, disaccharide), form(1, uronate), form(1, amino_sugar)],
        publish_extent=True,
    )


# Every stock here is owned elsewhere: the GUSB cohort and the free
# glucuronate pool by l08_arsk with its own delivery and retirement, the
# internalized hyaluronan by l11_stab2, the released lysosomal GlcNAc by
# l09_hexb with its export and salvage, and lysosomal aspartate by
# l02_aga. The internalized hyaluronan is spent only here, so it needs no
# policy, and the enzyme is read as a catalyst and retained.
parts: tuple[Component, ...] = (
    HyaluronanDisaccharideHydrolysis(
        enzyme=gusb, disaccharide=ha_in, uronate=glucuronate,
        amino_sugar=released_glcnac, inhibitor=asp,
    ).named("l10b_gusb_hyaluronan_disaccharide"),
)
start: dict[Stock, Quantity] = {}
