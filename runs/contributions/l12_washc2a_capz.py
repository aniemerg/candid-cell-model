"""Does FAM21A supply limit capping protein, or capping protein limit WASH?

Q641Q2 (WASHC2A/FAM21A) and P52907 (CAPZA1). Direct binding is
supported: PMID 20498093 (Jia et al., PNAS 2010;107:10442-7)
reconstituted the ~500 kDa WASH core from WASH1, FAM21, KIAA1033/SWIP,
strumpellin and CCDC53 and reports that FAM21 binds CAPZ directly and
inhibits its actin-capping activity. The FAM21 tail carries a capping
protein interaction (CPI) motif of the CARMIL family consensus
LxHxTxxRPKx(6)P (PMID 20357771, Hernandez-Valladares et al., NSMB
2010;17:497-503, CARMIL CPI:CP structure 3LK2, which names WASHCAP
/FAM21 as a family member). CPI peptides bind CP 1:1 and allosterically
lower its affinity for the barbed end, which both inhibits capping and
accelerates uncapping (PMID 25207437 review; PMID 32133840, McConnell
et al., Biochemistry 2020;59:1202-15, doi 10.1021/acs.biochem.0c00092,
compares CARMIL3, WASHCAP, CapZIP and CD2AP peptides and finds the
WASHCAP CPI active but ranked below CARMIL, with potency orders that
differ between the binding, capping and V-1 assays).

Shared membership versus direct binding. The two records supplied with
this question place FAM21 in larger endosomal assemblies through its
tail without any reported CP contact: PMID 25355947 (Phillips-Krawczak
et al., MBoC 2015) recruits the COMMD1/CCDC22/CCDC93 CCC complex by
binding the C-termini of CCDC22 and CCDC93 to FAM21, and PMID 29084197
(Shin et al., Nat Cell Biol 2017;19:1424-32) binds the TBC1D23
C-terminus to the WASH complex on endosome-derived vesicles. Those are
co-membership, so no CP subunit is added to the pentamer stock
cpx1172_closed of l12_washc2a here. Only the 1:1 FAM21A:CapZ contact is
modelled, and the activated endosomal complex enters as a required
context for the membrane-proximal arm, not as a CP carrier.

What changes and what another component sees. One FAM21A unit and one
CapZ alpha1:beta heterodimer form a 1:1 complex, so the same
available_washc2a cohort is partitioned between WASH core assembly
(WashCore.recruit in l12_washc2a) and CP binding: raising CapZ
withholds FAM21A from the pentamer, and raising FAM21A withholds the
capza1_capzb dimer of l01_capza1 from CapZProtection. The uncapping arm
returns capza1_capzb_terminal_actb to extra_barbed_end_capacity plus one
filament subunit, which l12_capg elongation, CapG and IQGAP1 capping and
l12_wash tubule scission all read. Capping protein is conserved: every
dimer taken off an end leaves inside the FAM21A complex and returns to
the free dimer pool on release.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_capza1 import cap, dimer
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_capg import vacant
from runs.contributions.l12_washc2a import exposed, fam
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CpiSequestration(Component):
    """Direct 1:1 CPI-motif capture of the CapZ heterodimer by FAM21A.

    Measured: the interaction itself and its inhibition of capping
    (PMID 20498093). Borrowed: unit-scale association 1/(U T), as used
    for the other FAM21A contacts in l11_dnajc13 and for the final WASH
    core capture in l12_washc2a. Assumed: 5 T occupancy (off 0.2/T).
    The CPI family reference affinities are tight (CD2AP CPI region
    Kd about 6 nM, CARMIL1 capping-protein-binding region below 1 nM),
    but PMID 32133840 ranks the WASHCAP peptide below CARMIL, so this
    sits between the 2 T escape used for merely assumed partners here
    and a sub-nanomolar dwell. The single rate pair absorbs the
    unresolved split between free FAM21A and the FAM21A tail presented
    by an assembled complex, and absorbs V-1 competition for the same
    CP surface, which is not represented in this cell.
    """
    factor: Stock = reads_amount(U)
    capping: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
    sequester = cycle(rate=binding * factor * capping,
                      per_cycle=[move(1, factor, held), spend(1, capping)], publish_extent=True)
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, factor), form(1, capping)])


class CpiUncapping(Component):
    """Allosteric uncapping at an activated endosomal WASH patch.

    A CapZ cap in l01_capza1 holds one barbed end, one terminal actin
    subunit and one dimer. Stripping it restores the end and that
    subunit intact and hands the dimer to FAM21A, so no capping protein
    is created or destroyed. Borrowed: the 0.25/(U T) extra-uncapping
    scale that l01_twf1 calibrated to double the 0.25/T basal CapZ
    release at unit factor; carried to 0.25/(U^2 T) because the
    exposed WASH complex is a required third input, so at 1 U free
    FAM21A and 1 U activated complex the added release again equals the
    basal rate. Assumed: that the activated complex, and not bulk
    cytosolic FAM21A, marks where CPI uncapping happens, which is the
    membrane-proximal actin assembly setting PMID 32133840 raises and
    the endosomal localisation of Q641Q2. With no exposed complex the
    arm is off, so a run without endosomal WASH keeps the l01_capza1
    and l01_twf1 cap balance unchanged. cpx1172_exposed is read, not
    consumed: the patch is retained and acts repeatedly.
    """
    factor: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    strip = parameter(0.25 / (U * U * T), nonnegative=True)
    uncap = cycle(rate=strip * factor * patch * capped,
                  per_cycle=[move(1, capped, end), form(1, polymer), move(1, factor, held)],
                  publish_extent=True)


held = cell.stock(cytosol, "washc2a_capza1_capzb", U)
parts: tuple[Component, ...] = (
    CpiSequestration(factor=fam, capping=dimer, held=held).named("l12_washcap_capz_binding"),
    CpiUncapping(factor=fam, patch=exposed, capped=cap, end=vacant,
                 polymer=filament, held=held).named("l12_washcap_uncapping"),
    Access(pool=held).named("l12_washcap_capz_access"),
)
# No synthesis or degradation is added here. available_washc2a is
# declared, started and now shared in l12_washc2a, and the FAM21A:CapZ
# complex only exchanges material with pools other modules already own.
# Compare WASH core assembly, free CapZ dimer and open barbed ends
# across FAM21A input at fixed CapZ, and across CapZ at fixed FAM21A.
start: dict[Stock, Quantity] = {held: 0 * U}
