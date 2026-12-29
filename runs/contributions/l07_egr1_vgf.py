"""R-HSA-9620663. EGR1 amplifies a CRE-loaded VGF promoter.

Measured. D'Arcangelo 1996 (PMID 8756618, PC12 cells, chimeric
vgf/beta-globin reporters, Ras and Trk mutants) finds three elements
behind NGF and Ras induction of vgf: a cyclic AMP response element
that binds ATF-1, ATF-2 and CREB in PC12 nuclear extracts; a novel
CCAAT element with unidentified binding proteins; and a G(S)G
element unusually placed between the TATA box and the start site
that binds NGFI-A, which is EGR1. The CRE and the CCAAT element are
each necessary but not sufficient. The GSG element amplifies the
response, and the paper's own model is persistent direct action at
the CRE and CCAAT elements coordinated with delayed action at the
GSG element, delayed because NGFI-A has to be induced first. Canu
1997 (PMID 9084409) adds the human promoter: TATA and CCAAT at
canonical distances, a CRE, an AP-1 site and several GC boxes, with
2.3 kb acting tissue-specifically and used efficiently only by
neuronal cells that express endogenous VGF, a positive region at
-458 to -204 and negative elements at -2305 to -573 and -458 to
-204; the region responds to NGF, cyclic AMP and phorbol ester.
Adams 2017 (PMID 28076410, PC12, 1 h ChIP) gives Vgf the highest
Egr1 % input of the set, and occupancy is still significantly higher
under NGF than EGF at 3 h. UniProt O15240 gives 615 residues, a 1-22
signal peptide, no transmembrane segment and secretory vesicle
localisation, so the chain takes the soluble route.

Not measured here: how much the GSG element amplifies, any rate or
occupancy, and the identity of the CCAAT-binding proteins.

What is new. The cell marks CREB1 at Ser133 with nuclear RSK
(l06_creb1) and so far that marked form loaded the MITF-M site, the
FOS sites, CBP and, with marked SRF, the EGR1 promoter itself
(l04_egr1_sre). Mobile nuclear EGR1 (l09_midn) had its own gene, the
NAB2 site, the EP300 reporter, midnolin delivery, CDK5R1, TRIB1, the
TF region and TPH1. Nothing put the two in series on one promoter.
Here they are: one marked CREB1 loads an open VGF promoter and that
loaded promoter templates at a base weight, then one EGR1 takes the
GSG element of an already loaded promoter and doubles the weight.
EGR1 cannot act on an unloaded promoter, which is how the measured
"amplifies, not sufficient" reading is kept. The message then takes
a shared SEC61-TRAP channel and ribosome and the shared signal
peptidase cuts the 1-22 peptide, as CDH19 does.

What becomes limiting, and who sees it. Two partners in series.
Marked CREB1 first: every loaded VGF promoter holds one away from
CBP, the MITF-M site, the FOS elements and the EGR1 promoter, so a
large VGF cohort damps EGR1's own induction, which then damps the
amplification here. Free EGR1 second: every occupied GSG element
withholds one from all the sites listed above. Further out the
message competes for ribosomes, the engaged chain for SEC61-TRAP
channels that CDH19 and the l06 soluble cohort want, and the chain
for the shared signal peptidase.

Borrowed. The l04_nkx28 open-dependent 1/(U T) capture and 2 T
residence for the CRE load, and the l07_hmgn3 reader contact at the
same scale for the GSG element on a loaded promoter. The twofold
amplified weight, which is the illustrative induced weight
l04_egr1_sre already uses at the EGR1 promoter. The l04_mnt
completion share and background denominator, and its message decay.
The l06_secretory 1/(U^2 T) capture and 1 T transit and the
l06_cdh1_spc 1/T cleavage at a 1 U midpoint, as CDH19 uses them.
0.001 U of synthetic locus weight from l04_nkx28.

Assumed. One marked CREB1 and one EGR1 per promoter. ATF-1 and
ATF-2, which the paper detects at the CRE alongside CREB, are not
separated and are folded into the marked CREB1 load. The CCAAT
element and its unidentified proteins are folded into the same
loaded state, so this file cannot show the measured independent
requirement for the CCAAT element. The AP-1 site and GC boxes of the
human promoter, and the negative elements at -2305 to -573 and -458
to -204, are not represented; the small cohort weight is what
absorbs the measured tissue restriction. Proprotein convertase
cleavage of proVGF into NERP-1, NERP-2 and TLQP-21, which UniProt
annotates, is a named next step and is not represented here.

Conditional on a stimulated neuroendocrine context: the promoter is
present, but marked CREB1 needs nuclear RSK and EGR1 needs its own
induction, so both start at zero and nothing templates by default.
Compare VGF message and ER proVGF at fixed marked CREB1 with and
without an EGR1 pulse, and watch the EGR1 promoter and the MITF-M
site for the CREB1 that the VGF promoter takes. Count one factor and
one promoter per state, one ribosome and one channel per engaged
chain, both returned on delivery, and one signal fragment per cut.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l06_creb1 as creb, transcription as tx, translation as tr
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l06_cdh1_spc import CadherinSignalRemoval, active as peptidase
from runs.contributions.l06_secretory import LuminalTransit, site
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_midn import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class VgfCreLoading(PromoterBinding):
    source = (
        "PMID 8756618, PMID 9084409. One marked CREB1 per open promoter, "
        "standing in for the ATF-1, ATF-2 and CREB cohort at the CRE and "
        "for the CCAAT element the paper shows is also necessary. Borrow "
        "the l04_nkx28 open-dependent 1/(U T) capture and 2 T residence."
    )


class VgfGsgElement(NucleosomeContact):
    source = (
        "PMID 8756618. One EGR1 (NGFI-A) at the GSG element between the TATA "
        "box and the start site, and only on an already loaded promoter, "
        "since the element amplifies and is not sufficient. Borrow the "
        "l07_hmgn3 reader contact, 1/(U T) and 2 T residence."
    )


class VgfOutput(Component):
    source = (
        "PMID 8756618. Loaded promoters template at a base weight and "
        "GSG-occupied promoters at the amplified weight; the amplification "
        "is measured in direction only, so borrow the twofold induced weight "
        "l04_egr1_sre uses at the EGR1 promoter. Borrow the l04_mnt "
        "completion share and background denominator."
    )
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    amplified: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    gain = parameter(2, nonnegative=True)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=message,
        rate=ac.elongation.turnover * productive
        * (loaded + gain * amplified) / (actb + aldh2 + 1 * U),
        publish_total=True,
    )


class VgfInsertion(LuminalTransit):
    source = (
        "UniProt O15240, 615 residues, signal 1-22, no transmembrane segment, "
        "secretory vesicle. Borrow the l06_secretory 1/(U^2 T) capture and "
        "1 T transit as CDH19 does. Elongation work and amino acids implicit."
    )


class VgfSignalRemoval(CadherinSignalRemoval):
    source = "UniProt O15240 signal 1-22. Borrow the shared SPC 1/T at a 1 U midpoint."


vacant, loaded, amplified = promoter = tuple(cell.stock(nucleus, key, U) for key in (
    "vgf_promoter_vacant", "vgf_promoter_creb1", "vgf_promoter_creb1_egr1",
))
message, inactive, busy, new, product, signal = cytosolic = tuple(
    cell.stock(cytosol, "vgf_" + key, U) for key in (
        "mrna", "inactive_mrna", "sec61_80s", "er_new", "er_cleaved", "er_signal",
    )
)
# Marked CREB1 keeps its one policy in l05_creb_mitf, mobile EGR1 its policy
# in l09_midn, SEC61-TRAP channels theirs in l06_srpsec61 and ribosomes
# theirs in translation. The signal peptidase is read and retained, not
# spent. Of the stocks declared here only the loaded promoter has two
# spenders, so it is the only one that takes a policy in this file.
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=loaded).named("l07b_vgf_loaded_access"),
    # The vacant cohort is now drawn by CRE loading and by the REST
    # silencer element of l04b_vgf_rest, so its one policy sits here with
    # the declaration.
    RemodelerAccess(pool=vacant).named("l07b_vgf_vacant_access"),
    VgfCreLoading(free=creb.marked, vacant=vacant, bound=loaded, opened=ac.opened,
                  closed=ac.closed).named("l07b_vgf_cre_loading"),
    VgfGsgElement(reader=mobile, free=loaded, bound=amplified).named("l07b_vgf_gsg_element"),
    VgfOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              loaded=loaded, amplified=amplified, message=message).named("l07b_vgf_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_vgf_message_decay"),
    VgfInsertion(template=message, channel=site, ribosome=tr.free,
                 complex_=busy, lumen=new).named("l07b_vgf_insertion"),
    VgfSignalRemoval(enzyme=peptidase, chain=new, product=product,
                     signal=signal).named("l07b_vgf_signal_removal"),
)
# One synthetic locus weight; both factors have to arrive for any output.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (loaded, amplified, *cytosolic)},
}
