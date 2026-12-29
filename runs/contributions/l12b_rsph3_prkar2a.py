"""Which RSPH3 state anchors PKA, and what does the released kinase act on?

Q86UC2 with the PKA regulatory subunit. PMID 19684019 (Jivan, Earnest,
Juang and Cobb 2009, J Biol Chem 284:29437-29445) found mammalian RSP3
in a yeast two-hybrid screen for partners of the active, phosphorylated
form of ERK2, showed that human RSPH3 interacts with ERK1/2 and is a
substrate of ERK1/2, and showed that RSPH3 works as an A-kinase
anchoring protein that scaffolds the cAMP-dependent protein kinase
holoenzyme, with that anchoring regulated by ERK1/2 activity and
phosphorylation.

Correcting the pairing from its own source. The record names PRKAR1A
(P10644, RI alpha) as the partner candidate. PMID 19684019 does not
report RI alpha. The regulatory subunits it reports RSPH3 binding are
RII alpha and RII beta. So the anchoring built here draws on the
existing RII alpha dimer pool (l12_wasf1 available_prkar2a_dimer) and
no RI alpha contact is implemented. The RI alpha states of
l12_prkar1a and the l01_akap4 RI-selective sheath sites are left
untouched. For the same reason the hepatocyte PRKAR1A abundance
(3.55e5 copies/cell, PMID 35579278) and half-lives (35.643 and
42.421 h, PMID 29449567) supplied with the record are not used here:
they belong to a subunit this mechanism does not involve, they are
liver values for a ciliary mechanism, and this file adds no second
loss for a dimer pool whose turnover another owner already carries.

Which state, and which substrate. The anchoring state is the
unphosphorylated one. ERK1/2 phosphorylation of RSPH3 is already
modeled in l12b_rsph3_iqub, which owns both the competent stalk and
the phospho form, so that module's phospho-RSPH3 simply cannot anchor
here: raising active ERK2, or removing the IQUB:calmodulin guard that
keeps ERK off the stalk, lowers the anchored pool. The anchored dimer
then loads catalytic chains and holds them inhibited until cAMP opens
it, which is the ordinary l12_prkar1b holoenzyme cycle, reused
unchanged by subclass. So the substrate that responds is whatever the
shared active PKA alpha pool acts on: directly the PLN Ser16 site of
l03_pkig, and with it the TNNI3 and MYBPC3 routes and every other
consumer of that pool. Sequestering chains on RSPH3 lowers free
kinase; cAMP returns two chains per dimer and raises it again.

A second thing other components see. Every dimer held on RSPH3 is one
fewer in the pool that WAVE1 (l12_wasf1), WAVE2 (l01_wasf2), AKAIN1
(l06_akain1), CRYBG3 (l06_crybg3) and ciliary transit into axonemal
AKAP14 (l01_akap14) draw on, so the Arp2/3 actin route and ciliary
anchoring respond to RSPH3 supply as well. That pool carried no
allocation policy while six components claimed it; this change adds
the single policy to its owner, l12_wasf1.

Units and provenance. Measured: the ERK1/2 interaction and
phosphorylation of RSPH3, the AKAP function, and its regulation by
ERK1/2 (PMID 19684019, mammalian RSP3 and human RSPH3). Borrowed:
1/(U T) association and the 2 T dwell from the l12_wasf1 WAVE1 anchor
and l01_akap14; the whole capture, cAMP opening and unloading cycle,
with four cAMP and two catalytic chains per dimer, from l12_prkar1b.
Assumed: one regulatory dimer per RSPH3, and that anchoring and the
RS1 maturation route of l12b_rsph3_iqub draw on the same competent
stalk, so a stalk anchoring a dimer is not simultaneously maturing
into a spoke. The record assigns no affinity, stoichiometry or
occupancy, and the direction of ERK control over anchoring is taken as
loss of the contact on phosphorylation, which is the simpler of the
two readings the abstract allows.

Illustrative comparison, not a prediction. At fixed cAMP, catalytic
chains and RII dimers, give competent RSPH3 at 0 and 1 U and compare
anchored dimers, free active PKA alpha, PLN Ser16 phosphate and WAVE1
occupancy. Then raise MEK1, which should move stalk into the phospho
form and release the anchored dimers, and raise IQUB, which should
oppose it. Implemented and parse-checked only; not exercised in any
run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pkig import active as catalytic, camp
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_prkar1b import RIbeta
from runs.contributions.l12_wasf1 import rii
from runs.contributions.l12b_rsph3_iqub import stalk
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RsphAnchoring(Component):
    source = (
        "PMID 19684019 reports RSPH3 anchoring of RII alpha and RII "
        "beta, regulated by ERK1/2 phosphorylation, with no affinity "
        "or stoichiometry. Assume one dimer per RSPH3 and borrow the "
        "1/(U T) encounter and 2 T dwell the l12_wasf1 WAVE1 anchor "
        "and l01_akap14 use for the same dimer. Only the "
        "unphosphorylated stalk appears here; the phospho form stays "
        "in l12b_rsph3_iqub and cannot anchor. Both partners are "
        "returned whole on release."
    )
    stalk: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * stalk * dimer,
                 per_cycle=[move(1, stalk, anchored), spend(1, dimer)], publish_extent=True)
    leave = cycle(rate=off * anchored, per_cycle=[move(1, anchored, stalk), form(1, dimer)])


class AnchoredHoloenzyme(RIbeta):
    source = (
        "Reuse the l12_prkar1b cycle unchanged on the anchored dimer: "
        "sequential capture of two catalytic chains at 1/(U T) per "
        "vacant site, concerted saturation by four cAMP with release "
        "of both chains, and 2 T nucleotide residence before "
        "unloading. PMID 19684019 says RSPH3 scaffolds the holoenzyme "
        "but measures no local cAMP sensitivity, so no shift from the "
        "free-dimer cycle is assumed. The chains return to the shared "
        "l03_pkig active pool, which is where the substrate response "
        "appears. The anchored RSPH3 itself is retained throughout."
    )


anchored = cell.stock(cytosol, "rsph3_prkar2a_dimer", U)
half, full, saturated = (
    cell.stock(cytosol, "rsph3_prkar2a_dimer_" + state, U)
    for state in ("one_c", "two_c", "four_camp")
)
states = (anchored, half, full, saturated)
parts: tuple[Component, ...] = (
    # The anchored dimer is claimed by its own release and by catalytic
    # capture, so it carries the one policy of its owner. The competent
    # stalk, the RII dimer pool, the catalytic chains and cAMP are all
    # policed by their owners (l12b_rsph3_iqub, l12_wasf1, l03_pkig and
    # the cyclase route); no policy for any of them is added here.
    Access(pool=anchored).named("l12b_rsph3_prkar2a_access"),
    RsphAnchoring(stalk=stalk, dimer=rii, anchored=anchored).named("l12b_rsph3_rii_anchor"),
    AnchoredHoloenzyme(dimer=anchored, kinase=catalytic, half=half, full=full,
                       signal=camp, saturated=saturated).named("l12b_rsph3_holoenzyme"),
)
# Count one RSPH3 and one RII alpha dimer in each of the four states, one
# catalytic chain in one_c, two in two_c and four cAMP in four_camp. Totals
# for RSPH3 also include the competent, guarded, ERK-engaged and phospho
# states of l12b_rsph3_iqub.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
