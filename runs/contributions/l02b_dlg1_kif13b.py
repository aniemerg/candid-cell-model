"""Q9NQT8 KIF13B/GAKIN. The limiting site is its own MAGUK-binding stalk,
held either by its motor domain or by DLG1.

The question's "binding site or subunit" has a measured answer for this
motor. PMID 17696365 (Yamada, Hanada, Chishti, Biochemistry
2007;46:10039-45; recombinant human GAKIN and human Dlg fragments,
in vitro binding and ATPase assays) reports that recombinant GAKIN
glides microtubules well but has little microtubule-stimulated ATPase in
solution, that the MAGUK-binding stalk (MBS) domain and the motor domain
make an intramolecular contact giving the globular, autoinhibited
conformation, and that direct binding of the SH3-I3-GUK module of human
Dlg to the MBS domain activates the microtubule-stimulated ATPase about
tenfold. The partner is established independently: PMID 10859302
(Hanada, Lin, Tibaldi, Reinherz, Chishti, J Biol Chem 2000;275:28774-84;
affinity purification, peptide sequencing and cDNA cloning from human
Jurkat J77 lymphocytes) shows GAKIN binding the guanylate kinase-like
domain of hDlg, with GAKIN mRNA ubiquitously expressed, and is the source
of this entry's "reorganization of the cortical cytoskeleton" lead. So
the MBS is one site with two occupants, and DLG1 supply, not motor
abundance, sets how much of the motor is in its active form.

Relation to l01_kif13b. That module owns available_kif13b, the MARK2
marks at Ser1381 and Ser1410 and the YWHAB retention of the marked chain,
and states that it infers no directional cargo flux. It leaves the
conformational state of available_kif13b unspecified. This module reads
that pool as the autoinhibited, globular form, which is what PMID
17696365 found recombinant GAKIN to be in solution, and adds the cargo
switch on top. Nothing in l01_kif13b is redeclared: available_kif13b
keeps its single declaration, starting amount and the share that
PolarityExclusion already places on it in that file.

What changes over time and what another component sees. One DLG1 binds
one autoinhibited KIF13B 1:1 through the MBS, giving dlg1_kif13b. Both
forms hydrolyse ATP in proportion to available microtubule polymer, with
the activated complex given ten times the autoinhibited rate, the one
measured number in these records. The polymer read is the same
microtubule_dimers pool that l06_ift74 traffics and that katanin severing
in l01_katanin, l01_katnal1 and l12_katnb1 extracts from, so severing
lowers KIF13B's work rate; and the ATP, ADP and phosphate legs debit the
same cytosolic pools those severing routes and the MARK2 marking of
l01_kif13b draw on, so the motor and the severing enzymes compete for
nucleotide. Raising DLG1 therefore shifts the motor into the form that
consumes an order of magnitude more ATP per unit polymer, and holding
DLG1 away withdraws it again; the motor is retained and reusable
throughout, and so is the cargo, which is released unchanged.

Context and conditionality. available_dlg1 is a conditional cytosolic
cohort of DLG1 competent to present its SH3-I3-GUK module, absent by
default, so a cell with no free DLG1 keeps only the basal autoinhibited
ATPase and the l01_kif13b balance is unchanged. PMID 10859302 finds hDlg
and GAKIN mainly cytoplasmic in resting T lymphocytes with hDlg moving to
the cap on CD2 cross-linking; that receptor input is not in this cell, so
the cohort stands in for it and is left at zero rather than driven.

Measured, borrowed, assumed.
  Measured: the GAKIN:hDlg GUK-domain interaction (PMID 10859302); the
    MBS-motor intramolecular contact, the autoinhibited solution state,
    and the roughly tenfold activation of microtubule-stimulated ATPase
    on SH3-I3-GUK binding to the MBS (PMID 17696365). Both use human
    proteins. The tenfold ratio is coded as the ratio of the two
    hydrolysis rates below and is the only transferred number.
  Borrowed: the 1/(U T) association and 2 T residence used across this
    cell's 1:1 cytosolic contacts, and the 1/(U^2 T) three-input
    hydrolysis form of KataninLikeCapture in l01_katnal1, so that one ATP
    is spent per turnover at unit enzyme, polymer and nucleotide.
  Assumed: every absolute rate on this illustrative U, T scale. No
    k_cat, K_M or affinity was taken from either record; only the ratio
    between the two states is theirs. Hepatocyte KIF13B 7.8e4 copies per
    cell (PMID 35579278, EV2 Tab3 row 9346) and half-lives 57.7 and 65.0 h
    (PMID 29449567, Data 2 row 2313) are whole-cell interphase values for
    the gene, not for a free autoinhibited cohort, and set no amount or
    loss here, as l01_kif13b also states.

What the rates absorb. One ATP per turnover is an effective work unit,
not a coupling ratio: PMID 17696365 measured a bulk microtubule-stimulated
ATPase, not steps, so the hydrolysis legs here stand for the whole
mechanochemical cycle and carry no step size, run length or direction.
The basal rate on the autoinhibited form stands for "little" activity,
which that record did not report as zero, so it is kept at one tenth and
not switched off; distinguishing a true zero would need the measurement.
The CAP-Gly domain's own microtubule contact (PMID 10859302) and the
PSD-95 GUK binding it also reports are separate sites and are not coded.
Whether the MARK2 marks of l01_kif13b change the MBS switch is not
reported and is unknown here, not zero: the marked and retained chains
are left out of the cargo arm.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_kif13b import mobile
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CargoSwitch(Component):
    """DLG1 binds the MBS and relieves KIF13B autoinhibition.

    Measured: the 1:1 contact between the SH3-I3-GUK module of human Dlg
    and the MBS domain of GAKIN, and that this is the same stalk the motor
    domain folds back onto (PMID 17696365); the GUK domain as the binding
    determinant (PMID 10859302). Borrowed: the 1/(U T) association and 2 T
    residence this cell uses for its other 1:1 cytosolic contacts.
    Assumed: that only the unmarked, autoinhibited cohort is bound, and
    that release returns the motor to the autoinhibited form rather than
    leaving it transiently open, which neither record resolves. The cargo
    is returned unchanged, so DLG1 is conserved and reusable.
    """
    cargo: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=association * cargo * motor,
                 per_cycle=[move(1, cargo, activated), spend(1, motor)],
                 publish_extent=True)
    unload = cycle(rate=dissociation * activated,
                   per_cycle=[move(1, activated, cargo), form(1, motor)])


class MicrotubuleAtpase(Component):
    """Microtubule-stimulated ATP hydrolysis by one KIF13B form.

    Instantiated twice, so the only difference between the autoinhibited
    motor and the DLG1-loaded complex is the rate, and the ratio between
    the two instances is the measured tenfold activation of PMID 17696365.
    Polymer is read and retained: the motor works on the lattice without
    consuming it, and the motor itself is retained, so this is catalysis
    and not a one-off. One ATP to ADP plus one phosphate per turnover is
    an effective work unit; see the module note on what it absorbs.
    """
    motor: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    hydrolyse = cycle(rate=turnover * motor * lattice * atp,
                      per_cycle=[move(1, atp, adp), form(1, pi)],
                      publish_extent=True)


cargo = cell.stock(cytosol, "available_dlg1", U)
activated = cell.stock(cytosol, "dlg1_kif13b", U)
parts: tuple[Component, ...] = (
    CargoSwitch(cargo=cargo, motor=mobile, activated=activated).named("l02b_dlg1_kif13b_load"),
    MicrotubuleAtpase(motor=activated, lattice=polymer, atp=atp_c, adp=adp_c,
                      pi=phosphate_c).named("l02b_dlg1_kif13b_atpase"),
    # One tenth of the activated rate: the measured ratio of PMID 17696365.
    MicrotubuleAtpase(motor=mobile, lattice=polymer, atp=atp_c, adp=adp_c, pi=phosphate_c,
                      turnover=0.1 / (U * U * T)).named("l02b_kif13b_basal_atpase"),
    Access(pool=cargo).named("l02b_available_dlg1_access"),
    synthesis(cargo, 0 * U / T,
              source="Conditional free DLG1 cohort presenting SH3-I3-GUK. Assumed, "
                     "stands in for the receptor input of PMID 10859302, which is "
                     "not in this cell."),
    degradation(cargo, 0.05 / T,
                source="Borrow the 20 T free-adaptor lifetime used across this cell. "
                       "Not measured for DLG1."),
)
# The activated state counts one DLG1 and one KIF13B chain. No turnover is
# added for KIF13B: available_kif13b, its marks and its retained form all
# belong to l01_kif13b, and the microtubule, ATP, ADP and phosphate pools
# to l06_ift74, l10_exchange and l10_nak. Vary available_dlg1 at fixed
# KIF13B and compare the loaded fraction, total hydrolysis per unit
# polymer, and the free chains left to the MARK2 route of l01_kif13b.
start: dict[Stock, Quantity] = {cargo: 0 * U, activated: 0 * U}
