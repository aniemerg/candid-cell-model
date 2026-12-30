"""An AKAP95-family protein docks on the KMT2A complex and speeds K4 transfer.

Reactome R-HSA-9821368 (release 99, nucleoplasm): AKAP8L binds the
MLL1 complex (KMT2A with WDR5, RBBP5, ASH2L and DPY30). Jiang et al.
2013 (Nat Struct Mol Biol 20:1156, PMID 23995757), human proteins
in a cell-free system and reporter cells: AKAP95 associates with
MLL complexes and directly enhances their H3K4 methyltransferase
activity. Depletion in mouse ES cells weakened retinoic acid gene
induction. The abstract tests AKAP95 (AKAP8). Reactome assigns the
paralog AKAP8L, and that transfer within the family is kept and
marked here. No affinity, fold or stoichiometry is taken.

Already present. Assembled KMT2A writes K4me0 to me1 to me2 on the
shared tail pool with nuclear SAM (l07_kmt2a). The same complex
gives its WRAD module to KMT2B, KMT2C and KMT2D (l07_kmt2b), loses
WDR5 reversibly (l07_wdr5) and is loaded with CREBBP at DBP, PER,
CRY, RORC and NR1D1 clock sites (l07_dbp). AKAP8L was not in the
cell.

Model. One AKAP8L docks on one assembled KMT2A complex and leaves
again. The docked complex makes both transfers at twice the plain
rate, one SAM to SAH each, and stays docked.

What limits. AKAP8L is the limiting partner. It is absent unless
supplied, against 1 U of complex. Each docked complex is withheld
from WRAD exchange and from clock-site loading, so those fall while
K4me1 and me2 rise, and the extra me2 feeds KMT2B completion, LSD1
and LSD2 erasure and SAM use. Count docked units in both the KMT2A
and AKAP8L totals.

Assumed. Twofold enhancement is illustrative. Docked complex and
docked AKAP8L are exempt from first-order loss for their 2 T stay.
The adaptor's PKA anchoring and nuclear matrix roles are not
represented. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs import expression_sources
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_kmt2a import K4Transfer, kmt2a, me0, me1, me2, sah, sam
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class AdaptorDocking(BAF45Binding):
    source = (
        "R-HSA-9821368, PMID 23995757. One adaptor per assembled complex. "
        "Assume 1/(U T) contact and 2 T residence. No measured affinity."
    )


class DockedTransfer(K4Transfer):
    source = (
        "PMID 23995757, direction only: AKAP95 directly enhances MLL "
        "complex methyltransferase activity. Assume twice the l07_kmt2a "
        "0.3/(U² T) scale with the same open-fraction access. The docked "
        "complex is the retained catalyst."
    )


akap8l, docked = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_akap8l", "kmt2a_complex_akap8l",
))
parts: tuple[Component, ...] = (
    synthesis(akap8l, 0 * U / T, source="Optional nuclear AKAP8L supply. Its expression is unknown, not zero."),
    degradation(akap8l, 0.1 / T, source="Assume 10 T free lifetime as for other nuclear adaptors."),
    # Docking and loss both draw free AKAP8L. KMT2A, the K4 states and
    # SAM keep their one policy each in l07_kmt2b, l07_prdm7, l07_lsd1
    # and l07_kmt2a. Only release draws the docked complex.
    RemodelerAccess(pool=akap8l).named("l04_akap8l_access"),
    AdaptorDocking(scaffold=kmt2a, partner=akap8l, assembled=docked).named("l04_akap8l_kmt2a_docking"),
    *(DockedTransfer(enzyme=docked, substrate=before, product=after, donor=sam, spent=sah,
                     opened=ac.opened, closed=ac.closed,
                     activity=0.6 / (U * U * T)).named("l04_akap8l_kmt2a_write_" + label)
      for label, before, after in (("me1", me0, me1), ("me2", me1, me2))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# AKAP8L (UniProt Q9ULX6) supplies the nucleus pool read by AdaptorDocking.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "AKAP8L", akap8l, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
