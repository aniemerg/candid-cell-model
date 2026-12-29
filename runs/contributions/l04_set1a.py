"""CXXC1 and WDR82 complete the SET1A and SET1B complexes, which trimethylate H3K4.

Reactome R-HSA-9821475 and R-HSA-9821476 (release 99, nucleoplasm):
CXXC1 and WDR82 bind the SET1A complex and the SET1B complex, whose
other members are the WRAD subunits WDR5, RBBP5, ASH2L and DPY30.
Both paralogs are kept in this one file because the measurement
below is that they differ only in the catalytic subunit, so they
share every class and partner here. Measured context:
- van Nuland et al. 2013 (Mol Cell Biol 33:2067, PMID 23508102):
  label-free quantitative mass spectrometry gave the subunit
  composition and stoichiometry of the human SET1/MLL complexes,
  with shared and unique interactors distributed over them. The
  abstract reports that stoichiometries were determined but gives no
  numeric ratio, so only the single-copy reading is taken.
- Lee and Skalnik 2008 (Mol Cell Biol 28:609, PMID 17998332): Wdr82
  is a C-terminal domain-binding protein that recruits the Setd1A
  H3-Lys4 methyltransferase complex to transcription start sites of
  transcribed human genes.
- Wu et al. 2008 (Mol Cell Biol 28:7337, PMID 18838538): Wdr82, a
  component of human Set1/COMPASS, regulates H3K4 trimethylation.
- Lee and Skalnik 2007 (J Biol Chem 282:13419, PMID 17355966),
  immunoprecipitation, mass spectrometry and in vitro assays: human
  Set1B shares 39% identity with Set1A and associates with a complex
  of about 450 kDa containing all five non-catalytic components of
  the Set1A complex, CFP1 (CXXC1), Rbbp5, Ash2, Wdr5 and Wdr82, so
  the two complexes "differ only in the identity of the catalytic
  histone methyltransferase". The Set1B complex trimethylates
  histone H3 at Lys4, and both Set1A and Set1B are widely expressed.
No rate or affinity is given in these abstracts.

New stocks. SETD1A, SETD1B and CXXC1 had none. All three are
declared here, each with one supply and one loss, and nowhere else.
Because both paralogs are widely expressed, they get equal default
supply; the 39% identity is sequence, not abundance. The partners are all
existing: free WDR5 and the pooled RBBP5:ASH2L:DPY30 set of
l07_wdr5, which KMT2A exchange and the CHD8 contact already draw on,
and available WDR82 of l04_zc3h4, which the restrictor targeting of
ZC3H4 and the PNUTS:TOX4:PPP1CA assembly of l07_wdr82 draw on. The
marks and the donor are the shared H3K4 cascade and nuclear SAM of
l07_kmt2a.

Model. One catalytic subunit, one WDR5 and one RAD set assemble a
core in one concerted reversible step, and the core releases all
three. CXXC1 and WDR82 then join the core together, the event's
step, and the complete complex carries the trimethylation that Wu
et al. assign to WDR82 and that Lee and Skalnik measured for Set1B
as well: it takes one H3K4me2 to me3 for one SAM to SAH, gated by
the shared open-chromatin fraction, and is retained. The SET1A and
SET1B arms run the same three steps with the same rates, since the
only measured difference between them is the catalytic subunit.

What limits, and what sees it. Every non-catalytic subunit is
shared, and now shared twice over: the two paralogs compete with
each other for WDR5, the RAD set, CXXC1 and WDR82 before either
competes with anything else. WDR5 and the RAD set are also taken
from KMT2A, whose exchange route must reassemble WRAD from the same
pools, so a SET1 cohort lowers intact KMT2A and with it H3K4 mono-
and dimethylation; WDR82 is taken from ZC3H4 restriction of early
terminated RNA and from the PNUTS phosphatase assembly, so SET1
competes with transcript restriction for the same partner, which is
the other side of the CTD binding Lee and Skalnik report. Above
those, a catalytic subunit or CXXC1 limits, since each is supplied
here alone. Raising one paralog therefore lowers the other complex
rather than simply adding trimethylation.
Downstream, the H3K4me3 pool was written only by the muscle SMYD1
cohort of l07_smyd1; SET1A and SET1B give it two generally expressed
sources, so
PHF8 linked-substrate recognition and KDM4C erasure have material,
and each me2 consumed is one withheld from LSD2 erasure. The donor
is taken from every other nuclear methyltransferase.

Assumed. One copy of each subunit per complex, the single-copy
reading of PMID 23508102. Concerted assembly at 1/(U² T) with 2 T
residence, and the same for the CXXC1 and WDR82 step: the order of
binding and the cooperativity within each step are absorbed, as
l07_oct4_autoloop does for its pair. Catalysis keeps the 0.3/(U² T)
coefficient and the accessibility gate of the K4Transfer of
l07_kmt2a, so no faster turnover is claimed for SET1A. Supplies of
0.05 U/T with 0.05/T losses hold each new subunit near 1 U, the
KMT2A values, and absorb translation and nuclear entry; bound
subunits are exempt. HCFC1 and the other interactors are not
represented: unknown, not zero. BOD1, which PMID 23508102 found to
discriminate the SET1B complex from SET1A, is in this cell only as
the mitotic phospho-Bod1 that inhibits PP2A-B56 in l12_bod1; which
form joins the complex is not resolved, so it is not assigned here
and the two arms are left otherwise identical. The CTD contact itself is not modelled, so
recruitment to start sites is implicit in the accessibility gate.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions.l04_zc3h4 import wdr82
from runs.contributions.l07_kmt2a import K4Transfer, me2, sah, sam
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_phf8 import me3
from runs.contributions.l07_wdr5 import rad, wdr5
from runs.nuclear_inventory import cell, nucleus


class CoreAssembly(Component):
    source = (
        "R-HSA-9821475 and PMID 23508102 for the subunit roster and a "
        "single copy of each. Assume one concerted 1/(U² T) assembly of "
        "SETD1A with WDR5 and one RBBP5:ASH2L:DPY30 set, and 2 T "
        "residence, as for other concerted nuclear assemblies. No rate "
        "is measured."
    )
    catalytic: Stock = reads_amount(U)
    wdr5: Stock = reads_amount(U)
    rad: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=assembly * catalytic * wdr5 * rad,
                 per_cycle=[spend(1, catalytic), spend(1, wdr5), spend(1, rad), form(1, core)])
    separate = cycle(rate=release * core,
                     per_cycle=[spend(1, core), form(1, catalytic), form(1, wdr5), form(1, rad)])


class PartnerDocking(Component):
    source = (
        "R-HSA-9821475; PMID 17998332 for the WDR82 contact with the "
        "Setd1A complex and PMID 23508102 for CXXC1 as a subunit. "
        "Assume both join in one concerted 1/(U² T) step with 2 T "
        "residence. Which binds first is not resolved."
    )
    core: Stock = reads_amount(U)
    cxxc1: Stock = reads_amount(U)
    wdr82: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    docking = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=docking * core * cxxc1 * wdr82,
                 per_cycle=[spend(1, core), spend(1, cxxc1), spend(1, wdr82), form(1, complete)])
    undock = cycle(rate=release * complete,
                   per_cycle=[spend(1, complete), form(1, core), form(1, cxxc1), form(1, wdr82)])


class Set1aTrimethyl(K4Transfer):
    source = (
        "PMID 18838538: Wdr82, a component of human Set1/COMPASS, "
        "regulates H3K4 trimethylation, so the completed complex "
        "carries the me2 to me3 step. Keep the 0.3/(U² T) coefficient "
        "and the open-chromatin gate of l07_kmt2a. One SAM per "
        "transfer. No rate of its own is measured."
    )


catalytic, cxxc1, core, complete = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_setd1a", "free_cxxc1", "setd1a_wdr5_rad", "setd1a_wdr5_rad_cxxc1_wdr82",
))
catalytic_b, core_b, complete_b = paralog = tuple(cell.stock(nucleus, key, U) for key in (
    "free_setd1b", "setd1b_wdr5_rad", "setd1b_wdr5_rad_cxxc1_wdr82",
))
# The RAD sets keep their one policy in l07_rbbp5, WDR82 its own in
# l07_wdr82, H3K4me2 its own in l07_lsd2 and nuclear SAM its own in
# l07_kmt2a. Free WDR5 gains a third draw here, so its one policy is
# added in its owner's file, l07_wdr5. Assembly and loss draw SETD1A,
# docking and loss draw CXXC1, and release and docking draw each core:
# all are owned here. Each complete complex is retained by catalysis,
# so only undocking draws it.
parts: tuple[Component, ...] = (
    pt.synthesis(catalytic, 0.05 * U / T, source="Assume supply balancing loss at 1 U free SETD1A, as for KMT2A."),
    pt.degradation(catalytic, 0.05 / T, source="Borrow the 20 T free KMT2A lifetime. Assembled SETD1A is exempt."),
    pt.synthesis(cxxc1, 0.05 * U / T, source="Assume supply balancing loss at 1 U free CXXC1."),
    pt.degradation(cxxc1, 0.05 / T, source="Borrow the same 20 T lifetime. Docked CXXC1 is exempt."),
    CoreAssembly(catalytic=catalytic, wdr5=wdr5, rad=rad, core=core).named("l04_set1a_core_assembly"),
    PartnerDocking(core=core, cxxc1=cxxc1, wdr82=wdr82,
                   complete=complete).named("l04_set1a_cxxc1_wdr82_docking"),
    Set1aTrimethyl(enzyme=complete, substrate=me2, product=me3, donor=sam, spent=sah,
                   opened=ac.opened, closed=ac.closed).named("l04_set1a_h3k4_trimethyl"),
    RemodelerAccess(pool=catalytic).named("l04_free_setd1a_access"),
    RemodelerAccess(pool=cxxc1).named("l04_free_cxxc1_access"),
    RemodelerAccess(pool=core).named("l04_setd1a_core_access"),
    # The complete SET1A complex is now drawn by its own undocking and by
    # the HCF-1 contact of l04b_hcfc1_set1a, so its one policy sits here
    # with the declaration.
    RemodelerAccess(pool=complete).named("l04_setd1a_complete_access"),
    # The SET1B arm. PMID 17355966: the same five non-catalytic
    # components and the same H3K4 trimethylation, so the same classes
    # and rates with SETD1B in place of SETD1A.
    pt.synthesis(catalytic_b, 0.05 * U / T, source=(
        "Assume the same supply as SETD1A: both paralogs are widely "
        "expressed (PMID 17355966), and no relative abundance is given.")),
    pt.degradation(catalytic_b, 0.05 / T, source="Borrow the same 20 T lifetime. Assembled SETD1B is exempt."),
    CoreAssembly(catalytic=catalytic_b, wdr5=wdr5, rad=rad, core=core_b).named("l04_set1b_core_assembly"),
    PartnerDocking(core=core_b, cxxc1=cxxc1, wdr82=wdr82,
                   complete=complete_b).named("l04_set1b_cxxc1_wdr82_docking"),
    Set1aTrimethyl(enzyme=complete_b, substrate=me2, product=me3, donor=sam, spent=sah,
                   opened=ac.opened, closed=ac.closed).named("l04_set1b_h3k4_trimethyl"),
    RemodelerAccess(pool=catalytic_b).named("l04_free_setd1b_access"),
    RemodelerAccess(pool=core_b).named("l04_setd1b_core_access"),
)
start: dict[Stock, Quantity] = {
    catalytic: 1 * U, cxxc1: 1 * U, core: 0 * U, complete: 0 * U,
    catalytic_b: 1 * U, **{s: 0 * U for s in (core_b, complete_b)},
}
