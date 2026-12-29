"""DNMT3L pairs with DNMT3A or DNMT3B and stimulates de novo methylation.

Reactome R-HSA-5334179 and R-HSA-5334164 (release 99, nucleoplasm):
DNMT3A:DNMT3L and DNMT3B:DNMT3L bind chromatin. Measured:
- Kareta et al. 2006 (J Biol Chem 281:25893, PMID 16829525),
  purified full-length human DNMT3A2 and DNMT3L under physiological
  buffers: maximal stimulation is reached at equimolar amounts of
  the two proteins, and the catalytic efficiency of DNMT3A2 rises up
  to 20-fold. DNMT3L strongly increases DNMT3A2 binding of SAM,
  while DNA binding is not appreciably improved.
- Ooi et al. 2007 (Nature 448:714, PMID 17687327): DNMT3L binds the
  extreme amino terminus of histone H3, the interaction is strongly
  inhibited by methylation of H3 lysine 4 and is insensitive to
  modifications at other positions; DNMT3L has no methyltransferase
  activity of its own and acts by recruiting or activating DNMT3A2.
- Suetake et al. 2004 (J Biol Chem 279:27816, PMID 15105426), human
  DNMT3L with mouse Dnmt3a and Dnmt3b in vitro: DNMT3L enhanced the
  methylation activity of both about 1.5 to 3-fold, dose dependently,
  and not that of Dnmt1. DNMT3L could not bind DNA but bound both
  enzymes, so the stimulation is a direct effect on catalytic
  activity rather than guidance to a sequence, and it held for every
  substrate sequence tested.
- Chen et al. 2005 (J Cell Biochem 95:902, PMID 15861382) reports
  the physical and functional interactions of human DNMT3L with the
  de novo family, DNMT3B included. Van Emburgh and Robertson 2011
  (Nucleic Acids Res 39:4984, PMID 21378119) finds Dnmt3b function
  modulated in vitro by Dnmt3L, Dnmt3a and splice variants; the
  variants are not resolved here. Holz-Schietinger et al. 2011 (PMID
  21979949) finds that DNMT3A oligomerisation sets the mechanism of
  de novo methylation; its oligomer states are not resolved here.

Two measured stimulation factors disagree and are kept apart rather
than averaged. Kareta used purified full-length human DNMT3A2 under
physiological buffers with preincubation and found up to 20-fold;
Suetake used mouse enzymes without those conditions and found 1.5 to
3-fold for both paralogs. The human DNMT3A2 figure is used for the
DNMT3A arm, the mouse range for DNMT3B, where no human figure was
found. The ratio between the two arms is therefore an artefact of
two experiments, not a measured difference between the paralogs.

Reused stocks. Free DNMT3A and free DNMT3B are the reader pools of
l07_kdm4a that K36 recruitment, the CBX4 SUMO transfer and their own
losses already draw on, with their one policy each in l07_cbx4_sumo
and l12_dnmt3b. Unmodified CpG dyads come from l12_dnmt3b, the
hemimethylated product is the DNMT1 maintenance substrate of
l07_dnmt1, and the donor is nuclear SAM of l07_kmt2a with its
H3K4me0 pool.

Model. A new nuclear DNMT3L pool, supplied and lost only here, pairs
1:1 and reversibly with free DNMT3A and, in a second arm, with free
DNMT3B: the measured stoichiometry for DNMT3A and the same taken for
DNMT3B. Each pair initiates methylation of an unmodified dyad at its
own measured multiple of the 0.3/(U^2 T) per-unit coefficient the
cell uses for both paralogs, scaled by the same H3K4me0
accessibility fraction l07_dnmt3a uses, since the contact is
K4-methylation sensitive and insensitive to other marks. One SAM
becomes one SAH per dyad and the pair is retained.

What limits, and what sees it. One DNMT3L pool now serves both
paralogs, so they compete for it: at low supply DNMT3L is the scarce
partner, and which arm wins follows free DNMT3A against free DNMT3B.
Above that supply the free readers limit. Each pair withdraws its
enzyme from K36-dock recruitment, and DNMT3A also from CBX4 tagging,
so a DNMT3L pulse moves de novo methylation from the K36me2 route to
the K4me0 route rather than simply adding to it. Both pairs compete
with recruited DNMT3A and DNMT3B for the same unmodified dyads and
for shared nuclear SAM, against the histone methyltransferases.
Their product enters the hemimethylated pool, so DNMT1 maintenance,
then MeCP2, MBD2 and MBD3L1 occupancy and TET2 oxidation all see
more. Count each paired unit once in its enzyme and in DNMT3L
totals.

Conditional. DNMT3L is germ line restricted, so supply starts at
zero and nothing changes in the default cell; the pulse is an
optional germ line or embryonic context.

Assumed. The 1/(U T) pairing and 2 T residence of other nuclear
contacts: the measured point is the equimolar optimum, not a rate.
The stimulation factors are applied to the effective coefficient the
cell already uses, which lumps the SAM-binding mechanism Kareta
identifies into one mass-action term; separating SAM affinity from
turnover would need a Km not given here. For DNMT3B the midpoint 2
of the measured 1.5 to 3-fold range is taken, a mouse figure applied
to the human enzyme. Free DNMT3L is held near its supply by a 0.05/T
loss, the DNMT3A value; paired DNMT3L is exempt. Implemented without
a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l07_dnmt1 import hemi
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_kdm4a import a as dnmt3a, b as dnmt3b
from runs.contributions.l07_kmt2a import me0, sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_dnmt3b import empty
from runs.nuclear_inventory import cell, nucleus


class DnmtPairing(NucleosomeContact):
    source = (
        "R-HSA-5334179; PMID 16829525: maximal stimulation at equimolar "
        "DNMT3L and DNMT3A2, measured. Take a 1:1 pair. Assume the "
        "1/(U T) contact and 2 T residence of other nuclear contacts; "
        "no association rate is measured. PMID 15861382 supports the "
        "physical interaction."
    )


class StimulatedInitiation(Component):
    source = (
        "PMID 16829525: catalytic efficiency of human DNMT3A2 increased "
        "up to 20-fold by DNMT3L, through SAM binding, with DNA binding "
        "unchanged. Measured factor on the 0.3/(U² T) effective "
        "coefficient of l07_dnmt3a. PMID 17687327: the contact needs "
        "unmethylated H3K4 and ignores other marks, so the same K4me0 "
        "accessibility fraction gates it. One SAM per dyad."
    )
    pair: Stock = reads_amount(U)
    permissive: Stock = reads_amount(U)
    dyad: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(20 * 0.3 / (U * U * T), nonnegative=True)
    initiate = cycle(
        rate=activity * pair * (permissive / (4 * U)) * dyad * donor,
        per_cycle=[move(1, dyad, single), move(1, donor, spent)], publish_extent=True,
    )


class Dnmt3bStimulation(StimulatedInitiation):
    source = (
        "R-HSA-5334164; PMIDs 15105426 and 15861382: DNMT3L binds "
        "Dnmt3b and raises its methylation activity about 1.5 to "
        "3-fold, measured with mouse enzymes in vitro, by a direct "
        "effect on catalysis and not by guiding it to DNA. Take the "
        "midpoint 2 on the same 0.3/(U² T) coefficient. PMID 21378119 "
        "supports the interaction; splice variants are not resolved."
    )
    activity = parameter(2 * 0.3 / (U * U * T), nonnegative=True)


free, pair, pair_b = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_dnmt3l", "dnmt3a_dnmt3l", "dnmt3b_dnmt3l",
))
# Free DNMT3A keeps its one policy in l07_cbx4_sumo, free DNMT3B its
# own in l12_dnmt3b, the unmodified dyads theirs in l07_dnmt3a and
# nuclear SAM its own in l07_kmt2a. Both pairings and the loss draw
# free DNMT3L, owned here.
parts: tuple[Component, ...] = (
    pt.synthesis(free, 0 * U / T, source=(
        "Optional germ line or embryonic DNMT3L input. Zero by default: "
        "the protein is germ line restricted and its amount here is not "
        "a measured quantity.")),
    pt.degradation(free, 0.05 / T, source="Borrow the 20 T free DNMT3A lifetime. Paired DNMT3L is exempt."),
    DnmtPairing(reader=free, free=dnmt3a, bound=pair).named("l04_dnmt3a_dnmt3l_pairing"),
    StimulatedInitiation(pair=pair, permissive=me0, dyad=empty, single=hemi, donor=sam,
                         spent=sah).named("l04_dnmt3l_stimulated_initiation"),
    DnmtPairing(reader=free, free=dnmt3b, bound=pair_b).named("l04_dnmt3b_dnmt3l_pairing"),
    Dnmt3bStimulation(pair=pair_b, permissive=me0, dyad=empty, single=hemi, donor=sam,
                      spent=sah).named("l04_dnmt3b_dnmt3l_initiation"),
    RemodelerAccess(pool=free).named("l04_free_dnmt3l_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
