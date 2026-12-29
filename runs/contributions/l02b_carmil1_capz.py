"""P47755 CAPZA2 with CARMIL1. The limiting part is the CPI site on the
CapZ stalk, not either actin-binding subunit.

Which site is limiting. CAPZA2's own actin-binding surface sits on the top
of the mushroom cap, and the regulatory CPI site is on the stalk, distant
from it (PMID 20357771, Hernandez-Valladares et al., Nat Struct Mol Biol
2010;17:497-503, CARMIL CPI:CP co-crystal). One CPI site per heterodimer is
the bottleneck every CapZ regulator in this cell competes for: CapZIP
(l12_rcsd1, l02_rcsd1_capza2), WASHCAP/FAM21A (l12_washc2a_capz) and CD2AP
are the named CPI family in that same structural alignment, CRACD
(l12_cracd_capza2) and V-1/myotrophin (l02_mtpn_capz) occupy CP as well.
This module adds the member the alignment ranks highest and the only one
whose human cell-level loss-of-function is on record, CARMIL1.

What recruitment and release change. Three arms, all on the CAPZA2:CAPZB
dimer and cap of l12_capza2, all driven by the lamellipodial_carmil1 pool
that l01_carmil1 already declares:

  1. Capture. One CARMIL1 binds one soluble CAPZA2:CAPZB 1:1 through the
     CPI site. Reuses CpiSequestration from l12_washc2a_capz unchanged, so
     the two CPI proteins in this cell now take the dimer by the same form
     and compete for it.
  2. Uncapping. CARMIL1 strips a CAPZA2 cap off a barbed end. PMID 22411988
     (Kim, Ravilious, Sept, Cooper, J Biol Chem 2012;287:15251-62) rules out
     steric blocking and shows the CARMIL CP-binding region acts on a freely
     accessible site of CP that is already bound to a filament barbed end,
     changing the conformation of CP's actin-binding surface. PMID 20357771
     likewise reports CPI peptides uncapping CP-bound filaments.
  3. V-1 exchange. CARMIL1 retrieves CP from the myotrophin complex. PMID
     24778263 (Fujiwara, Remmert, Piszczek, Hammer, Proc Natl Acad Sci USA
     2014;111:E1970-9): CARMIL "can readily retrieve CP from the CP:V-1
     complex, thereby converting inactive CP into a version with moderate
     affinity for the barbed end", and the cellular concentrations of V-1
     and CP measured there argue that most CP is V-1-sequestered at steady
     state. That makes mtpn_capza2_capzb, not the free dimer, the reservoir
     the limiting site is drawn from, and l02_mtpn_capz previously let it
     empty only by spontaneous escape.

Downstream, what another component sees. Arm 2 returns one barbed end to
extra_barbed_end_capacity plus one intact filament subunit, which l12_capg
elongation and capping, l01_gsn, l12_wash scission and the formin and
Ena/VASP routes all read. Arms 1 and 3 together run a catalytic cycle:
CARMIL1 pulls CP out of the myotrophin complex and hands it back to the
free capza2_capzb pool, which feeds AlphaTwoCap in l12_capza2, so raising
CARMIL1 raises strong capping from the sequestered reservoir while arm 2
lowers it at ends already capped. The two directions oppose, which is the
point of PMID 24778263: CARMIL does not simply uncap, it moves CP between
states. CARMIL1 is also now partitioned between CP and the TRIO scaffold
of l01_carmil1, so loading CP withholds CARMIL1 from Rac1 exchange and
vice versa. Capping protein is conserved throughout: no chain is created
or destroyed, every dimer taken off an end leaves inside a CARMIL1 complex
and returns to the free pool on release.

Context. lamellipodial_carmil1 is the cohort at a protruding edge. PMID
24778263 finds CARMIL recruited to the plasma membrane only at cell edges
undergoing active protrusion, and PMID 19846667 (Liang, Niederstrasser,
Edwards, Jackson, Cooper, Mol Biol Cell 2009;20:5290-305, human cultured
migrating cells) localises CARMIL1 to lamellipodia and macropinosomes and
reports that CARMIL1 knockdown loses lamellipodial actin and impairs
protrusion. The pool is absent by default, so a cell that is not
protruding keeps the l12_capza2, l01_twf1 and l02_mtpn_capz balance
unchanged. The gate is the pool itself; no separate patch stock is used,
unlike CpiUncapping in l12_washc2a_capz, because PMID 22411988 needs no
third partner for CARMIL to reach CP on an end.

Measured, borrowed, assumed.
  Measured: the 1:1 CPI contact and its position on the CP stalk (PMID
    20357771); uncapping of barbed-end-bound CP by the CARMIL CP-binding
    region and its allosteric, non-steric mechanism (PMID 22411988);
    retrieval of CP from CP:V-1 by CARMIL and V-1 excess over CP in cells
    (PMID 24778263); human CARMIL1 lamellipodial localisation and the
    actin and protrusion phenotype of its knockdown (PMID 19846667).
  Borrowed: the biochemistry is vertebrate but not human. PMID 16054028
    (Yang, Pring, Wear, Huang, Cooper, Svitkina, Zigmond, Dev Cell
    2005;9:209-21) used mouse CARMIL, which binds CP with high affinity,
    lowers its barbed-end affinity and raises Arp2/3-seeded polymerisation
    in extracts; PMIDs 22411988, 20357771 and 24778263 use non-human CP
    and CARMIL constructs. Human identity rests on the CPI alignment of
    PMID 20357771 and on PMID 19846667. PMID 32133840 ranks CPI peptide
    potency with CARMIL above WASHCAP, which is why arm 1 is given no
    weaker a contact than the WASHCAP one it reuses.
  Assumed: every rate on this illustrative U, T scale. No affinity or rate
    constant was transferred from any of these records.

What the rates absorb. CARMIL1's CP-binding region binds CP sub-
nanomolar, so the physical complex outlives the 4 T implied by the 0.25/T
release used here. That release is not a measured k_off: it stands for the
functional hand-back of CP to end-binding competence, and it absorbs the
step this module does not represent, that CP:CARMIL is itself a weak
capper which associates with and dissociates from the barbed end rapidly
(PMID 24778263). Collapsing that weak-capping species into "returns to the
free dimer" keeps the cycle's direction and its effect on strong capping
while leaving out the transient occupancy of ends by CP:CARMIL, which
would need its own cap state. Whether CARMIL1 also uncaps the CAPZA1 dimer
of l01_capza1 is expected from the shared CAPZB stalk but is not coded
here; it is unknown in this cell, not zero.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.contributions.l01_carmil1 import scaffold as carmil
from runs.contributions.l02_mtpn_capz import held_two as sequestered, mtpn
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_capg import vacant
from runs.contributions.l12_capza2 import cap, dimer
from runs.contributions.l12_washc2a_capz import CpiSequestration
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CarmilCpiCapture(CpiSequestration):
    source = (
        "PMID 20357771 one CPI motif per CP heterodimer, measured. Reuses "
        "the WASHCAP form and its borrowed unit-scale 1/(U T) association. "
        "Release is raised from the WASHCAP 0.2/T to 0.25/T, the basal CapZ "
        "uncapping rate of l01_capza1, because here it carries the functional "
        "return of CP to end-binding competence rather than CARMIL1 k_off, "
        "which PMID 32133840 and the sub-nanomolar CARMIL1 CP-binding region "
        "both put well below the WASHCAP value. Assumed."
    )


class CarmilUncapping(Component):
    """CARMIL1 strips a CAPZA2 cap from a barbed end and keeps the dimer.

    A CAPZA2 cap in l12_capza2 holds one barbed end, one terminal actin
    subunit and one CAPZA2:CAPZB dimer. Stripping it restores the end and
    that subunit intact and hands the dimer to CARMIL1, so no capping
    protein and no actin is created or destroyed.

    Measured: PMID 22411988 shows the CARMIL CP-binding region binds a
    freely accessible site on CP already bound to a barbed end and uncaps
    allosterically, not sterically; PMID 20357771 reports CPI peptides
    uncapping CP-bound filaments. Borrowed: the 0.25/(U T) extra-uncapping
    scale that l01_twf1 calibrated so that 1 U of factor doubles the 0.25/T
    basal CapZ release, kept at two inputs rather than the 0.25/(U^2 T) of
    l12_washc2a_capz, whose third input is the endosomal WASH patch that
    CARMIL1 does not need. Assumed: that one CARMIL1 is consumed into the
    complex per uncapping event, and that uncapping and soluble capture
    use the same CPI site, so both draw on the same pool.
    """
    factor: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    strip = parameter(0.25 / (U * T), nonnegative=True)
    uncap = cycle(rate=strip * factor * capped,
                  per_cycle=[move(1, capped, end), form(1, polymer), move(1, factor, held)],
                  publish_extent=True)


class CarmilVoneExchange(Component):
    """CARMIL1 retrieves CP from the myotrophin complex; V-1 is released.

    One mtpn_capza2_capzb unit holds one myotrophin and one of each CapZ
    chain, so taking the dimer out returns one free myotrophin to
    available_mtpn and leaves the chains inside the CARMIL1 complex. Nothing
    is created or destroyed and the myotrophin is reusable, which is why
    PMID 24778263 calls this an exchange rather than a release.

    Measured: the exchange itself, and that cellular V-1 is in excess of CP
    so most CP is sequestered at steady state (PMID 24778263). Borrowed:
    nothing numeric. Assumed: the unit-scale 1/(U T) association used for
    the other CP contacts in this cell, read as "readily" in that record; a
    one-way reaction, since the reverse would need CARMIL1 displacement by
    V-1, which PMID 24778263 does not support at these relative amounts;
    and that CARMIL1 reaches the CAPZA2-containing complex, the alpha form
    this question concerns, with no reported isoform preference.
    """
    factor: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    retrieve = cycle(rate=exchange * factor * inactive,
                     per_cycle=[move(1, factor, held), move(1, inactive, released)],
                     publish_extent=True)


held = cell.stock(cytosol, "carmil1_capza2_capzb", U)
parts: tuple[Component, ...] = (
    CarmilCpiCapture(factor=carmil, capping=dimer, held=held,
                     off=0.25 / T).named("l02b_carmil1_capz_binding"),
    CarmilUncapping(factor=carmil, capped=cap, end=vacant, polymer=filament,
                    held=held).named("l02b_carmil1_uncapping"),
    CarmilVoneExchange(factor=carmil, inactive=sequestered, held=held,
                       released=mtpn).named("l02b_carmil1_v1_exchange"),
    Access(pool=held).named("l02b_carmil1_capz_access"),
)
# One CARMIL1 and one of each CapZ chain per held unit. No synthesis or
# degradation is added: lamellipodial_carmil1 is declared, started and now
# shared by its owner l01_carmil1, where it is a conditional protruding-edge
# cohort with no turnover of its own, and the CapZ chains, barbed ends and
# filament subunits exchanged here all belong to modules that already own
# them. Vary lamellipodial_carmil1 at matched myotrophin, CapZIP, CRACD and
# FAM21A and compare capped CAPZA2 ends, free capza2_capzb, free myotrophin
# and CARMIL1 left for the TRIO scaffold of l01_carmil1.
start: dict[Stock, Quantity] = {held: 0 * U}
