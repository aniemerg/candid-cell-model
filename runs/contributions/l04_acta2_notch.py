"""The Notch ternary induces ACTA2 at a CBF-1 site, and HEY1 blocks it.

Reactome R-HSA-9604664 (release 99): ACTA2 gene expression is
stimulated by NOTCH1, NOTCH2 and NOTCH4 with MAML coactivators. Tang
et al. 2008 (Circ Res 102:661, PMID 18239137): hairy-related
transcription factors inhibit Notch-induced smooth muscle alpha-actin
expression by interfering with the interaction of the Notch
intracellular domain and CBF-1 complex with the CBF-1-binding site.
So the one reference gives both halves: induction through a CBF-1
element and its block by a HEY factor. No occupancy, fold change or
rate is given.

Its own element, not the SRF site. The ACTA2 SRF sites of l07_mkl1
carry MKL1, myocardin and the silencing ELK1 contact of
l07_srf_acta2. The element here is the CBF-1 site the paper names,
so it is supplied separately and writes into the same shared ACTA2
message: one gene, two kinds of element, as for BDNF promoter I in
l04_npas4_bdnf.

Reused stocks. The activator is the NICD1:RBPJ:MAML1 ternary of
l05_notch3, which the NOTCH3, HES1, HEY1 and MYC promoters, the CDK8
module and the NCOR displacement of l04_rbpj_ncor also draw on, and
which carries its own sharing policy. The repressor is free HEY1,
translated in l04_hey1_kdr from the nuclear RNA of l04_nfix, with its
one policy there; it already holds Sp1-occupied KDR promoters and
nuclear RUNX2. The message, its decay and the maturation route into
contractile actin stay with l07_mkl1.

Model. One ternary takes a vacant CBF-1 element with the
open-chromatin gate and the occupied element writes the ACTA2
message at the weight l07_mkl1 gives a competent site. Separately,
one HEY1 takes a free ternary into a held complex that has no
promoter contact, which is how the measured interference is
represented: the factor acts on the complex, not on the DNA. That
held state is named for the complex, not the gene, because
l04_hey1_notch already uses the HEY1 promoter name for the ternary
sitting on the HEY1 gene.

What changes. With a released NICD1 pulse, ACTA2 message rises
through this element, so more precursor matures into the contractile
actin of l12_acta2_motor and the caldesmon and myosin states of
l12_cald1_myh11. HEY1 opposes it: because HEY1 itself is a Notch
target through the KDR cohort's RNA, a Notch pulse that makes HEY1
also damps this element, and every ternary held is one withheld from
the NOTCH3, HES1, HEY1 and MYC promoters too. Each HEY1 spent here
is one not holding a KDR promoter or nuclear RUNX2. Sum the vacant,
occupied and held states for their totals.

Assumed. One ternary per element and one HEY1 per ternary, with the
open-dependent 1/(U T) encounter and 2 T residence used for other
promoters and nuclear contacts; the directions are measured, the
rates are not. Treating the held ternary as wholly unable to reach
the element is an upper bound on interference the paper reports
without a figure. NOTCH2 and NOTCH4 intracellular domains have no
pools of their own, so the NICD1 ternary stands for the
alternatives, and HEY2 and HES1 have no protein pools, so HEY1
stands for the hairy-related factors: unknown, not zero.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l05_notch3 as n, l07_mkl1 as gene, transcription as tx
from runs.contributions.l04_hey1_kdr import hey1
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.nuclear_inventory import cell, nucleus


class Cbf1Element(PromoterBinding):
    source = (
        "R-HSA-9604664; PMID 18239137: the NICD and CBF-1 complex acts "
        "at a CBF-1-binding site of the smooth muscle alpha-actin gene. "
        "One ternary per element. Borrow the open-dependent 1/(U T) "
        "encounter and 2 T residence used for other promoters."
    )


class HairyInterference(NucleosomeContact):
    source = (
        "PMID 18239137: hairy-related factors interfere with the "
        "interaction of the NICD:CBF-1 complex with its site. One HEY1 "
        "per ternary, held off DNA. Assume the 1/(U T) contact and 2 T "
        "residence of other nuclear readers. No measured affinity."
    )


vacant, occupied, held = states = tuple(cell.stock(nucleus, key, U) for key in (
    "acta2_cbf1_site", "acta2_cbf1_nicd1_rbpj_maml1", "nicd1_rbpj_maml1_held_by_hey1",
))
# The ternary carries its own sharing policy in l05_notch3 and free
# HEY1 keeps its one policy in l04_hey1_kdr. The ACTA2 message keeps
# its decay and maturation in l07_mkl1. Every stock declared here is
# drawn by one component.
parts: tuple[Component, ...] = (
    Cbf1Element(free=n.complexed, vacant=vacant, bound=occupied, opened=ac.opened,
                closed=ac.closed).named("l04_acta2_cbf1_binding"),
    gene.Acta2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     available=occupied, message=gene.message).named("l04_acta2_cbf1_output"),
    HairyInterference(reader=hey1, free=n.complexed, bound=held).named("l04_acta2_hey1_interference"),
)
start: dict[Stock, Quantity] = {vacant: 0.001 * U, occupied: 0 * U, held: 0 * U}
