"""The KMT2B complex is held at the Wnt-looped MYC gene and writes H3K4me3.

Reactome R-HSA-3364026 (release 99, nucleoplasm): the MLL2 complex,
recruited with BCL9, PYGO and MEN1 to TCF/LEF:CTNNB1 at the MYC
enhancer, trimethylates H3K4 with AdoMet to AdoHcy. The menin
subunit identifies this MLL2 as KMT2B. Sierra et al. 2006 (Genes
Dev 20:586, PMID 16510874), human cell lines: the beta-catenin
C-terminal activation domain associates with MLL-type SET1
complexes, and H3K4 trimethylation at MYC follows beta-catenin
recruitment and falls when APC removes it. PMID 16756492 is a
review. No rate, occupancy or stoichiometry is taken.

Already present. The Wnt-looped MYC state holds TCF7L2, beta-catenin
and TBL at both enhancer ends and templates MYC message
(l07_tcf7l2_myc). Assembled KMT2B with WRAD completes K4me2 to K4me3
on the shared tail pool with nuclear SAM (l07_kmt2b), and the
trimethyl pool is read by TAF3, SGF29, JADE1, CHD1, PHF8 and SPIN4
sites and reset by demethylases.

Model. One assembled KMT2B complex docks on one MYC loop. While
engaged it keeps writing me2 to me3 on the shared pool at its usual
scale, one SAM to SAH per transfer, and the loop templates MYC at
twice the plain-loop weight. Release returns loop and enzyme.

What distinguishes the changed form. The engaged loop cannot
dissolve, so more MYC message is made per beta-catenin contact, and
the trimethyl mark made there adds to the pool the me3 readers see.
Loops are scarce and the enzyme usually in excess, so loop number
limits. An engaged enzyme is withheld from WRAD exchange with KMT2A.
BCL9, PYGO, MEN1 and H2B ubiquitination are permissive and implicit.
Count each engaged unit once in loop, slot and KMT2B totals.

Assumed. MYC-gene tails are not separated from the shared K4 pool,
so the local mark is represented by the engaged state and its
doubled output, an illustrative weight. KMT2B defaults to zero, so
the route is silent until it is supplied. No tested behavior is
claimed.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, reads_amount
from runs import accessibility as ac
from runs.contributions import l07_kmt2b as b, transcription as tx
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_kmt2a import K4Transfer, me2, sah, sam
from runs.contributions.l07_phf8 import me3
from runs.contributions.l07_tcf7l2_myc import loop, message
from runs.nuclear_inventory import cell, nucleus


class MethylaseDocking(BAF45Binding):
    source = (
        "R-HSA-3364026, PMID 16510874. One KMT2B complex per MYC loop. "
        "Assume 1/(U T) contact and 2 T residence, as for other contacts "
        "at this locus. No measured affinity."
    )


class EngagedCompletion(K4Transfer):
    source = (
        "R-HSA-3364026. Engaged KMT2B keeps the l07_kmt2b terminal "
        "transfer, 0.3/(U² T) with shared access, one SAM per SAH. "
        "The enzyme is retained."
    )


class EngagedMycOutput(Component):
    source = (
        "PMID 16510874, direction only: H3K4me3 at MYC tracks activation. "
        "Assume twice the plain-loop Pol II share while KMT2B is engaged. "
        "Message joins the HuR-accessible MYC pool."
    )
    engaged: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=message,
        rate=2 * ac.elongation.turnover * productive * engaged / (actb + aldh2 + 1 * U),
        publish_total=True,
    )


engaged = cell.stock(nucleus, "myc_wnt_loop_kmt2b_wrad", U)
# The loop has its policy in l07_zic2, the assembled enzyme in l07_kmt2b,
# K4me2 in l07_lsd2 and SAM in l07_kmt2a. Only release draws the engaged state.
parts: tuple[Component, ...] = (
    MethylaseDocking(scaffold=loop, partner=b.active, assembled=engaged).named("l04_myc_loop_kmt2b_docking"),
    EngagedCompletion(enzyme=engaged, substrate=me2, product=me3, donor=sam, spent=sah,
                      opened=ac.opened, closed=ac.closed).named("l04_myc_loop_kmt2b_write"),
    EngagedMycOutput(engaged=engaged, productive=ac.productive, actb=tx.actb_available,
                     aldh2=tx.aldh2_available, message=message).named("l04_myc_loop_kmt2b_output"),
)
start: dict[Stock, Quantity] = {engaged: 0 * U}
