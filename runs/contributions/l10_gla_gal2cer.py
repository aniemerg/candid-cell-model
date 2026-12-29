"""R-HSA-9841189. The other GLA substrate, Gal2Cer, hands GalCer to GALC.

l09_gla gives alpha-galactosidase A one substrate, Gb3Cer, whose cleavage
yields lactosylceramide for GLB1. This event is the same enzyme on
galabiosylceramide (Gal-alpha1,4-Gal-beta1-ceramide, Gal2Cer), where
removing the terminal alpha-galactose leaves galactosylceramide instead,
which is a different next stage: GALC in l09_galc, not GLB1.

Verified references. PMID 3014515, Proc Natl Acad Sci USA 83:4859-63,
1986, the cDNA for the mature human enzyme, for identity. PMID 8804427,
FEBS Lett 393:74-6, 1996, measured in a detergent-free liposomal system
that only saposin B, of the sphingolipid activator proteins, stimulates
degradation of globotriaosylceramide by recombinant human lysosomal
alpha-galactosidase. That is the partner this event names as PSAP
(195-273), and it is the honest answer to what limits the step: without
presentation by saposin B the membrane-embedded lipid is not available
to the soluble hydrolase at all.

What is assumed. Presentation is now read from the saposin B pool
l10_saposin_b owns, on the same assumed 0.1 U half-occupancy as the two
arms in l09_gla; the ARSA, GALC, ASAH1 and GBA1 steps whose events also
name PSAP still carry it as nonlimiting and should read the same pool. The
turnover and 1 U half-response are borrowed from l09_gla, which borrowed
them from GALC, and equal affinity for Gal2Cer and Gb3Cer is an
assumption with no measured comparison behind it.

Competition, with the asymmetry stated. The sites are the active GLA
pool l09_gla owns. This branch carries both substrates in its
denominator, so Gb3Cer occupancy throttles it, while the Gb3 arm in
l09_gla has no reciprocal term and still counts the capacity generously
when both lipids are present. Written this way the new branch cannot
overstate its own turnover; adding the reciprocal term belongs to that
module.

What another component sees. The galactosylceramide formed joins the
pool l09_arsa owns, which l09_galc hydrolyses to ceramide and which
carries the allocation policy l10_asah1 placed on it, so a Gal2Cer pulse
raises GALC substrate and, through it, the lysosomal ceramide that ASAH1
and NAAA share. The free galactose joins the lysosomal pool l09_galc
owns and exports. The substrate pool starts at 0 U as an optional pulse,
an unspecified input rather than a claim of absence; Gal2Cer synthesis
is not represented in this cell. Implemented and parsed only, not
exercised.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_arsa import product as galcer
from runs.contributions.l09_galc import sugar
from runs.contributions.l09_gla import gb3, gla
from runs.contributions.l10_saposin_b import saposin_b
from runs.nuclear_inventory import cell


class GalabiosylCleavage(Component):
    source = (
        "R-HSA-9841189, PMID 3014515 for the enzyme and PMID 8804427 for "
        "the saposin B requirement, read here as an occupancy of the pool "
        "l10_saposin_b owns. Borrow the 1/T turnover and 1 U half-response of "
        "l09_gla, assume equal affinity for the two glycolipids, an "
        "acidic lumen and buffered water. One terminal galactose per "
        "cleavage; the denominator stays at or above 1."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    galactose: Stock = reads_amount(U)
    # Gated by the same saposin B occupancy as the two arms in l09_gla,
    # on the same assumed 0.1 U half-presentation.
    activator: Stock = reads_amount(U)
    presentation = parameter(0.1 * U, within=(0.001, 1000))
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    cleave = cycle(
        rate=turnover * enzyme * activator / (presentation + activator)
        * (substrate / half) / (1 + substrate / half + competitor / half),
        per_cycle=[move(1, substrate, residual), form(1, galactose)], publish_extent=True,
    )


gal2cer = cell.stock(lysosome, "galabiosylceramide", U)
route = GalabiosylCleavage(enzyme=gla, substrate=gal2cer, competitor=gb3, residual=galcer,
                           galactose=sugar, activator=saposin_b).named("l10_gla_gal2cer_cleavage")
parts: tuple[Component, ...] = (route,)
# No enzyme supply, loss or policy here: l09_gla owns the GLA cohort and
# this file owns only the Gal2Cer pool, of which it is the one consumer.
# Compare GALC extent and lysosomal ceramide across a Gal2Cer pulse at
# matched Gb3Cer, where both lipids share one enzyme.
start: dict[Stock, Quantity] = {gal2cer: 0 * U}
