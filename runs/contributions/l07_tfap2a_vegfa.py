"""An AP-2alpha dimer on the VEGFA promoter excludes its basal output.

R-HSA-8864737. PMID 14744778 (LNCaP-LN3 prostate cancer cells,
which lack AP-2, with forced AP-2alpha expression) found VEGF
down-regulated 14.7-fold, AP-2 repressing VEGF transcription by
competing with the activator Sp3, and far lower tumor incidence in
nude mice. The abstract names no binding region or affinity.

Use the AP-2alpha homodimer of l07_tfap2a and the VEGFA165 promoter
of l04_znf24, whose free site carries the basal output. One dimer
holds one site and gives it no output, as ZNF24 does. Sp3 is not
resolved on this site, so competition is represented by exclusion
of the productive free state. Take 1/(U T) association as elsewhere
and set residence to 13.7 T so that 1 U dimer leaves about 1/14.7
of sites free before chromatin gating. That uses the measured fold
as a calibration under two assumptions, forced expression near
1 U and full repression per occupied site. It is replaceable.

The promoter cohort is supplied only for a VEGFA producer, so the
effect stays conditional. Compare 0 and 1 U AP-2alpha at equal
promoter weight. Follow VEGFA165 message, ER chains, COPII load
left for other cargo and secreted ligand reaching VEGFR2. The
dimer held here is lost to the CDH1, TGFA, CGA and ESR1 footprints.
One dimer per occupied site, returned intact. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l04_znf24 import site
from runs.contributions.l07_tfap2a import dimer
from runs.nuclear_inventory import cell, nucleus


class Ap2VegfaSite(PromoterBinding):
    source = (
        "PMID 14744778: 14.7-fold lower VEGF with forced AP-2alpha. Borrow 1/(U T) "
        "association. Residence 13.7 T is a calibration at an assumed 1 U dimer."
    )


held = cell.stock(nucleus, "vegfa_site_tfap2a_dimer", U)
# The dimer keeps its one policy in l07_tfap2a and the free site its one
# in l04_znf24. The held site is drawn only by its own release.
parts: tuple[Component, ...] = (
    Ap2VegfaSite(free=dimer, vacant=site, bound=held, opened=ac.opened, closed=ac.closed,
                 release=0.073 / T).named("l07_vegfa_tfap2a_site"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
