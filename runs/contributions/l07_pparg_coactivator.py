"""Ligand-selective coactivator recruitment to the PPARG:RXRA promoter.

R-HSA-9843120 recruits coactivators to the liganded PPARG:RXRA
heterodimer, listing MED1, MED10, MED12, MED13 and CCNC as complex
members and AJUBA as a regulator, with no stoichiometry. Its listed
references are PMIDs 10558993, 11027271, 10882139 and 20660480.

Measured, and the reason this is not one generic coactivator step.
Yang 2000 (PMID 11027271, Mol Cell Biol) reports discrete roles for
the two receptors: a single DRIP subunit, DRIP205 (TRAP220, PBP, now
MED1), binds PPARgamma directly, and PPARgamma and RXR interacted with
DRIP205 and p160 proteins in a ligand-dependent way, so that at
physiological concentrations RXR-specific ligands induced only p160
binding to RXR while PPARgamma-specific ligands recruited DRIP205 but
not p160. Both arms are built here, each conditional on its own
ligand, because this cell already carries both: cytosolic oleate as
the weak PPARgamma agonist read in l07_pparg_corepressor, and the
9-cis-retinoate that l10_aldh1a1 makes. The paper reports that the
selectivity was not seen in every interaction assay, so treat the
clean split as the physiological-concentration limit, not an absolute.

Measured, borrowed direction. Puigserver 1999 (PMID 10558993,
Science) showed PGC-1 gaining activity only on docking to PPARgamma,
which then permits SRC-1 and CBP/p300 binding. That second, PGC-1
dependent layer is not built here: PPARGC1A has stocks in
l03_ppargc1a, l10_pgc1_p38 and l07_clk2_pgc1, and CREBBP and EP300 in
runs.acetylation and l07_auts2, so it is a connected next step for
whoever takes it, and unknown rather than zero in the meantime.
PMID 10882139 is the pair structure already used in
l07_pparg_corepressor. PMID 20660480 (Han 2010) is PPARgamma
repression of SIRT1, a different event, and this cell has a SIRT1
promoter already, so it is also left for its own claim.

Where it acts. Recruitment is to the PPARgamma2:RXRalpha-occupied
ELOVL3 promoter of l10_pparg, the one DNA-bound pair state this cell
has. The free pair of l04_pparg_rxra carries no ligand state by its
owner's design, and the 9-cis-retinoate state exists only on the
corepressor-held pair, so both ligands are read here as free pool
concentrations with the 1 U midpoint convention of
l07_pparg_corepressor and neither is consumed. Bound ligand is taken
as negligible against the pool, as there.

What becomes limiting, and who sees it. Each loaded promoter holds one
competent core Mediator from the 1 U pool of l07_mediator, or one free
NCOA1 from the pool of l07_ncoa1. Core Mediator is the scarcer and
more contested of the two: the same pool supplies PIC docking in
l04_mediator_pic under its 3/T allocation, the MED12/13 kinase module
in l07_mediator, the CDK19 module in l07_cdk19, MED13 redocking in
l04_med13_loss and the CBP-to-Mediator exchange at the positive TRE in
l04_thrb_med1. So a PPARgamma agonist pulse now withdraws core
Mediator from Pol II loading itself. Free NCOA1 is shared with ESR1 in
l07_ncoa1, liganded FXR in l10_fxr_p160 and the PPARalpha elements of
l04_acadm_ppara and l04_me1_ppara, so the RXR-ligand arm is felt there
instead. Each loaded promoter also leaves the bare occupied pool, so
it is no longer available for PIAS1 SUMO1 transfer in l10_pparg: the
loaded state is protected from that licensing step while it lasts,
which is a consequence of the states, not a measured protection.

Downstream. A loaded promoter transcribes at twice the bare weight, so
more ELOVL3 message, more ER elongase, and more C18:0 condensation
with malonyl-CoA in l10_pparg, which draws the shared malonyl pool
against FASN. The occupied promoter it leaves no longer templates at
its bare weight, so the net effect of one recruitment is one extra
unit of weight, not three.

Amounts and rates, all borrowed or assumed. Contact 1/(U T) and 2 T
residence, as for the other nuclear coactivator and promoter contacts
in this cell, equal for both coactivators so only ligand and supply
bias the choice; a 1 U ligand midpoint for both arms; and the twofold
activated weight of l07_foxa2. The output component repeats the
l04_mnt template exactly apart from that weight, including its lack of
an opening gate, so the loaded and bare states are compared on one
form. The event's MED1 count in primary human hepatocytes, 2.11e4
copies per cell (Niu, PMID 35579278, estimated median of three),
cannot be converted here: the 1 U core pool stands for the whole
competent core cohort in illustrative units with no copies-per-U
convention, and MED10, MED12, MED13 and CCNC are inside the existing
core and kinase module rather than counted separately. AJUBA has a
stock in l01_ajuba but the event gives it only a regulatory role with
no direction, so it is unknown here, not zero.

Conditional on an adipocyte context with a ligand: the promoter cohort,
PPARgamma2 supply, lipolytic oleate and 9-cis-retinoate are all
optional in their owners, so nothing is recruited in the generic
baseline. Compare matched PPARgamma2 and promoter supply across
oleate alone, 9-cis-retinoate alone and both, and follow ELOVL3
message and elongase, free core Mediator with PIC docking and Pol II
loading, free NCOA1 with its other receptors, and the SUMO1-marked
fraction that is no longer made. Implemented and parsed only, not run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, reads_amount, spend,
)
from runs import accessibility as ac
from runs.contributions import l07_mediator as med, l10_pparg as pparg, transcription as tx
from runs.contributions.l01_lipe import oleate
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l10_aldh1a1 import cis_acid
from runs.nuclear_inventory import cell, nucleus


class LigandSelectiveRecruitment(Component):
    source = (
        "PMID 11027271. One coactivator per occupied promoter, recruited "
        "only in proportion to its own receptor's ligand. Assume 1/(U T) "
        "contact, 2 T residence and a 1 U ligand midpoint, equal for both "
        "coactivators so supply and ligand alone decide. The ligand is "
        "read, not consumed, as in l07_pparg_corepressor. Departure "
        "returns the coactivator intact."
    )
    occupied: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    midpoint = parameter(1 * U)
    recruit = cycle(
        rate=association * occupied * coactivator * ligand / (midpoint + ligand),
        per_cycle=[spend(1, occupied), spend(1, coactivator), form(1, loaded)],
        publish_extent=True,
    )
    depart = cycle(
        rate=release * loaded,
        per_cycle=[spend(1, loaded), form(1, occupied), form(1, coactivator)],
    )


class CoactivatedTemplate(Component):
    source = (
        "PMID 11027271 for the sign only. The l04_mnt template with the "
        "twofold activated weight of l07_foxa2 per loaded promoter, and "
        "rapid processing and export folded into template arrival as at "
        "the bare ELOVL3 promoter. No opening gate, so loaded and bare "
        "states are compared on one form. The twofold is borrowed."
    )
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    gain = parameter(2, nonnegative=True)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=message,
        rate=ac.elongation.turnover * gain * productive * available / (actb + aldh2 + 1 * U),
        publish_total=True,
    )


med_loaded, p160_loaded = (cell.stock(nucleus, key, U) for key in (
    "elovl3_pparg2_core_mediator", "elovl3_pparg2_ncoa1",
))
# Core Mediator keeps the class-level allocation of l04_mediator_pic and
# free NCOA1 the policy of l07_ncoa1. The occupied promoter gained a
# third and fourth draw here, so its one policy was added in its owner,
# l10_pparg. Each loaded state is drawn only by its own departure.
parts: tuple[Component, ...] = tuple(
    part
    for coactivator, loaded, ligand, label in (
        (med.core, med_loaded, oleate, "core_mediator"),
        (ncoa1, p160_loaded, cis_acid, "ncoa1"),
    )
    for part in (
        LigandSelectiveRecruitment(occupied=pparg.active, coactivator=coactivator, loaded=loaded,
                                   ligand=ligand).named(f"l07_elovl3_pparg2_{label}_recruit"),
        CoactivatedTemplate(productive=ac.productive, actb=tx.actb_available,
                            aldh2=tx.aldh2_available, available=loaded,
                            message=pparg.message).named(f"l07_elovl3_pparg2_{label}_output"),
    )
)
# No coactivator loaded at the start.
start: dict[Stock, Quantity] = {med_loaded: 0 * U, p160_loaded: 0 * U}
