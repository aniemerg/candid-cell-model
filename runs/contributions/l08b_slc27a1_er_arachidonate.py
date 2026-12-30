"""R-HSA-428990. SLC27A1 carries free arachidonate across the ER membrane.

Reactome human release 99 places the step at the ER membrane between
free arachidonate in the cytosol and free arachidonate in the ER lumen,
and its curator note says cytosolic acid released by phospholipases
feeds eicosanoid synthesis in the lumen. The encoded stoichiometry of
the same record runs the other way, lumen in and cytosol out. The
record also states that human SLC27A1 is not characterised
experimentally: both the location (PMID 15897321) and the transport
activity (PMID 7954810) are inferred from mouse Slc27a1.

That conflict is not resolvable from the source, and no coupled ion or
nucleotide is given for the translocation, so this file does not pick a
direction. One saturable SLC27A1 site carries the acid both ways with
the same constant, the carrier is read and never consumed, and the
standing amounts on the two faces set the net flux. Replace the
symmetric form if a driving force is measured.

Evidence by kind. Measured: PMID 7954810 (Schaffer and Lodish 1994,
Cell) expression-cloned murine adipocyte FATP and measured long-chain
fatty-acid uptake in transfected cells; PMID 15897321 (Garcia-Martinez
et al. 2005, Am J Physiol Cell Physiol) delivered FATP1 to cultured
human muscle cells and found it on intracellular membranes rather than
mainly at the surface, which is the basis for an ER-membrane site;
PMID 6810878 (Irvine 1982, Biochem J) that mammalian cells hold free
arachidonate very low, which is why both free pools start empty here.
Borrowed: the mouse transport activity, and the 0.5/(U T) carrier
constant taken from the 0.5/T ER-face passage of l08_fatp4 so that 1 U
of SLC27A1 matches that borrowed scale. Assumed: the 1 U site midpoint,
also from l08_fatp4, and equal accessible volumes on the two faces.

What changes and who sees it. The source is the cytosolic free
arachidonate declared in l11_alox12, the destination the ER-lumen pool
declared here, and they move in opposite directions. ALOX12 in
l11_alox12 and the CYP4F2 omega-hydroxylation in l06_hete20 both read
the cytosolic pool and see less of it; FATP4 trapping in l08_fatp4 and
ACSL4 draw on the same pool. The carrier is the one SLC27A1 membrane
cohort declared in l10_fatp1, which also runs palmitate ligation there
and the C24:0 capture in l08_fatp1_c24, so raising SLC27A1 raises this
crossing together with those, and its l10_fatp1 degradation ends all
three. Only l10_fatp1 declares that stock, its start and its turnover.

What uses the delivered cargo. PTGS1 works with its active site in the
ER lumen (R-HSA-140355, R-HSA-140359), so the lumenal acid is its
substrate. The cyclooxygenase step takes one acid and two O2 to PGG2
(PMID 4521806, PMID 4776443) and the peroxidase step reduces PGG2 to
PGH2 by two electrons (PMID 4514999). Reactome leaves the reductant as
a generic hydrogen donor; glutathione is the usual cosubstrate in vitro
and is the only reduced thiol pool in this cell, so two GSH from
l06_cth give the two electrons and one GSSG goes to the l06_gsr
cytosolic pool, which couples this branch to NADPH there. Water and
protons are buffered. PGH2 is formed into the single cytosolic pgh2
stock owned by l02_hpgds, which lumps the move from the lumenal site to
the HPGDS and PTGES2 sites into the same step; until now nothing in the
cell produced PGH2, so HPGDS (PGD2) and PTGES2 (HHT and
malondialdehyde) respond to this crossing for the first time.

Active enzyme. PTGS1 is counted as active-site equivalents, following
l02_hpgds, not as dimers. Apo sites take one heme b each from the
l03_gower pool, which Reactome gives as two per dimer. Apo synthesis is
zero and conditional, as elsewhere in this cell, so with no PTGS1 and
no heme pulse the lumenal branch is off and the carrier alone changes
the two acid pools; that zero is a scenario choice, not a claim that
the enzyme is absent. Self-inactivation during catalysis is long
established for prostaglandin endoperoxide H synthase (Smith and Lands,
Biochemistry 1972, sheep vesicular gland; non-human, no human figure
located), so a small fraction of turnovers retires a holoenzyme to a
spent pool. Whether its heme is released is unresolved, and it is kept
with the spent enzyme here rather than returned.

Compare lumenal arachidonate, PGH2 and 12S-HPETE at equal PLA2 release
as SLC27A1 varies, including zero. Count the C20 chain across both free
pools, PGG2, PGH2 and the l02_hpgds and l02_ptges2 products. Two O2 per
PGG2 and two GSH per PGH2 are accounted on the oxygen and glutathione
pools. Implemented, not exercised.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l02_csad import oxygen
from runs.contributions.l02_hpgds import pgh2
from runs.contributions.l03_gower import heme
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_gsr import gssg
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_fatp1 import surface
from runs.contributions.l11_alox12 import acid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CarrierPassage(Component):
    source = (
        "R-HSA-428990 with the direction left open as described above. "
        "Borrow 0.5/(U T) from the 0.5/T ER-face passage of l08_fatp4 so "
        "that 1 U of carrier reproduces that scale, and assume its 1 U "
        "acid midpoint. One site, so the two directions compete for it "
        "and equal amounts give no net flux. The carrier is read only "
        "and is retained; l10_fatp1 owns its stock, start and turnover."
    )
    carrier: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    lumenal: Stock = reads_amount(U)
    permeation = parameter(0.5 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _site = half / (half + cytosolic + lumenal)
    inward = flow(source=cytosolic, target=lumenal,
                  rate=permeation * carrier * cytosolic * _site, publish_total=True)
    outward = flow(source=lumenal, target=cytosolic,
                   rate=permeation * carrier * lumenal * _site, publish_total=True)


class LumenalCyclooxygenase(Component):
    source = (
        "R-HSA-140355 and R-HSA-140359, both in the ER lumen. PMID "
        "7947975 (Barnett et al. 1994) purified and characterised human "
        "PTGS1 from a baculovirus system; take a 5 micromolar "
        "arachidonate midpoint, which is 0.4 U on the 12.6 micromolar "
        "per U free-acid scale pinned in l11_alox12. PMID 9139685 "
        "(Swinney et al. 1997) reports allosteric behaviour of PGHS-1 "
        "toward arachidonate, so the single hyperbolic term is an "
        "approximation. Turnover 1/T and the 1 U oxygen midpoint are "
        "placeholders matching l02_hpgds and l03_por, not kcat values. "
        "Assume 1/(U T) for the two-body heme association. "
        "Peroxidation is set ten-fold above the cyclooxygenase step so "
        "PGG2 stays small, as the peroxidase is the faster activity; "
        "the 0.1 U glutathione midpoint is assumed. The lumenal "
        "reductant pool is not resolved and is drawn from the one "
        "cytosolic glutathione stock, which overstates its lumenal "
        "availability."
    )
    apo: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    lumenal: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    endoperoxide: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    prostaglandin: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half_acid = parameter(0.4 * U, within=(0.001, 1000))
    half_gas = parameter(1 * U, within=(0.001, 1000))
    peroxidation = parameter(10 / (U * T), nonnegative=True)
    half_thiol = parameter(0.1 * U, within=(0.001, 1000))
    # Roughly 1400 turnovers before inactivation is the figure usually
    # quoted for this enzyme; 7e-4 retirements per turnover is that
    # figure as an order of magnitude, borrowed and replaceable.
    retirement = parameter(0.0007, nonnegative=True)
    mature = cycle(rate=loading * apo * cofactor,
                   per_cycle=[spend(1, apo), spend(1, cofactor), form(1, holo)])
    _cox = (turnover * holo * lumenal / (half_acid + lumenal)
            * gas / (half_gas + gas))
    oxygenate = cycle(rate=_cox,
                      per_cycle=[spend(1, lumenal), spend(2, gas), form(1, endoperoxide)],
                      publish_extent=True)
    retire = cycle(rate=retirement * _cox, per_cycle=[move(1, holo, spent)])
    reduce_pgg2 = cycle(
        rate=peroxidation * holo * endoperoxide * thiol / (half_thiol + thiol),
        per_cycle=[spend(1, endoperoxide), spend(2, thiol),
                   form(1, prostaglandin), form(1, disulfide)],
        publish_extent=True,
    )


# Declared here with their starting amounts. The project keeps ER species
# in the cytosol compartment handle under an er_ name, as l08_fatp4,
# l06_hete20 and l01_fads1 do, so no new compartment is introduced.
# Both lumenal species start empty, which is a cleared ER lumen rather
# than an unknown: PMID 6810878 holds free arachidonate very low.
lumenal = cell.stock(cytosol, "er_lumen_arachidonate", U)
pgg2 = cell.stock(cytosol, "er_lumen_prostaglandin_g2", U)
# PTGS1 apo, heme-loaded and self-retired cohorts. Zero apo synthesis is
# a conditional pulse, as in l08_fatp1_c24 and l03_por, not an absence.
apo = cell.stock(cytosol, "er_lumen_apo_ptgs1", U)
holo = cell.stock(cytosol, "er_lumen_ptgs1_heme", U)
spent = cell.stock(cytosol, "er_lumen_retired_ptgs1", U)
parts: tuple[Component, ...] = (
    CarrierPassage(carrier=surface, cytosolic=acid, lumenal=lumenal).named("l08b_slc27a1_er_passage"),
    LumenalCyclooxygenase(apo=apo, cofactor=heme, holo=holo, spent=spent, lumenal=lumenal,
                          gas=oxygen, endoperoxide=pgg2, thiol=gsh, disulfide=gssg,
                          prostaglandin=pgh2).named("l08b_ptgs1_lumenal_route"),
    # The return crossing and PTGS1 both draw the lumenal acid, so it
    # needs one allocation policy; reuse the shared l09_turnover helper
    # with its 2/T ceiling rather than a parallel copy.
    Access(pool=lumenal).named("l08b_er_lumen_arachidonate_access"),
    synthesis(apo, 0 * U / T, source="Conditional ER PTGS1 delivery; no ongoing supply assumed."),
    degradation(apo, 0.1 / T, source="Borrow the 10 T active lifetime used across these files."),
    degradation(holo, 0.1 / T, source="Same 10 T scale; heme loading is not assumed to stabilise."),
    degradation(spent, 0.1 / T, source="Retired sites clear on the same borrowed 10 T scale."),
)
start: dict[Stock, Quantity] = {
    lumenal: 0 * U, pgg2: 0 * U, apo: 0 * U, holo: 0 * U, spent: 0 * U,
}

parts = (*parts, *shared_draws(apo, holo))
