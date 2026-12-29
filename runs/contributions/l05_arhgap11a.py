"""Q6P4F7 ARHGAP11A (MP-GAP). A nuclear reserve of RhoGAP released
to cortical RhoA-GTP in M phase.

PMID 27957544 (Florio et al., Sci Adv 2016, transfected cells):
ARHGAP11A lowers RhoA-GTP, unlike truncated ARHGAP11B. Zanin et
al., Dev Cell 2013;26:496 (human cells) name it the main GAP limiting
RhoA during mitosis and cytokinesis. UniProt places it in
the nucleus. Assumed link: the interphase nuclear pool gains access
to the cortex when the envelope opens, with active cyclin B-CDK1 of
l06_ireb2 as the proxy for that state. No interphase cortical action.

Released GAP captures the shared membrane RhoA-GTP of l02_arhgap18
and returns RhoA-GDP plus one phosphate, through the encounter law of
l05_arhgap19. At matched cyclin B-CDK1 and GEF compare RhoA-GTP left
for ROCK2 and DIAPH1, and ARHGAP19 turnover, with and without the
reserve. GAP is conserved over reserve + released + engaged + loss.
RhoA is conserved across GTP, engaged and GDP membrane states.

Unresolved: the import carrier, any mitotic phosphorylation of the
GAP, spatial restriction by asters, and the nuclear p53 contact
(Xu et al., Cell Rep 2013). Rates are borrowed or assumed model scales.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_arhgap18 import membrane, signal
from runs.contributions.l05_arhgap19 import CorticalEncounter
from runs.contributions.l06_ireb2 import pair as cdk1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class EnvelopeRelease(Component):
    source = (
        "Assumed. Release at 1/(U T) with active cyclin B-CDK1, standing "
        "for envelope opening at mitotic entry. Re-entry at 1/T is "
        "suppressed with half point 0.1 U kinase, so the pool returns to "
        "the nucleus once the kinase falls. Absorbs envelope disassembly "
        "and reassembly, import carriers and Ran state."
    )
    cdk: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    release = parameter(1 / (U * T), nonnegative=True)
    retrieve = parameter(1 / T, nonnegative=True)
    half = parameter(0.1 * U, within=(0.001, 1000))
    leave = flow(source=reserve, target=released, rate=release * cdk * reserve)
    enter = flow(source=released, target=reserve, rate=retrieve * released * half / (half + cdk))


class MitoticRhoGap(CorticalEncounter):
    source = (
        "PMID 27957544 and Zanin et al. 2013, RhoA. Borrow the ARHGAP19 "
        "encounter: capture 2/(U T), escape and catalysis 1/T, the "
        "ARHGAP18 dilute slope of 1/(U T). One RhoA per GAP. A held "
        "unit is GTP-loaded and unavailable to effectors."
    )


reserve = cell.stock(nucleus, "arhgap11a_reserve", U)
released = cell.stock(cytosol, "released_arhgap11a", U)
engaged = cell.stock(cytosol, "arhgap11a_rhoa_gtp", U)
parts: tuple[Component, ...] = (
    EnvelopeRelease(cdk=cdk1, reserve=reserve, released=released).named("l05_arhgap11a_release"),
    MitoticRhoGap(available=released, rho=signal, held=engaged, resting=membrane,
                  pi=phosphate_c).named("l05_arhgap11a_rhoa"),
    *(Access(pool=x).named("l05_arhgap11a_access_" + label) for x, label in (
        (reserve, "reserve"), (released, "released"), (engaged, "rhoa"),
    )),
    synthesis(reserve, 0.05 * U / T, source=(
        "Assumed effective nuclear arrival, no Translation exists. "
        "Lumps expression, which peaks toward G2/M, and import."
    )),
    degradation(reserve, 0.1 / T, source="Assume 10 T lifetime, as for active ARHGAP18."),
)
# Reserve at its supply balance, 0.05 U/T over 0.1/T. Nothing released.
start: dict[Stock, Quantity] = {reserve: 0.5 * U, released: 0 * U, engaged: 0 * U}
