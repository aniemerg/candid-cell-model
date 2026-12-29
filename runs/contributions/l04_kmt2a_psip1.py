"""PSIP1 joins the KMT2A:menin complex and tethers it to H3K36me3.

Reactome R-HSA-9818954 (release 99, nucleoplasm): PSIP1 (LEDGF)
binds MLL1 and MEN1. Yokoyama and Cleary 2008 (Cancer Cell 14:36,
PMID 18598942): menin links MLL proteins with LEDGF on target
genes, and LEDGF contact with chromatin is needed there. Huang et
al. 2012 (Nature 482:542, PMID 22327296): one menin pocket binds
MLL1, and the menin:MLL1 pair presents the LEDGF surface. van
Nuland et al. 2013 (Mol Cell Biol 33:2067, PMID 23508102) describe
Psip1 as an H3K36me interactor found with MLL complexes. Titles and
abstracts only. No affinity or rate is taken.

Already present. The KMT2A complex with menin (l04_kmt2a_men1_hcfc1)
and the H3K36 methyl states with their writers, KDM4A, KDM4B and
KDM2A erasers and readers (l07_kdm4a). PSIP1 was not in the cell.

Model. One PSIP1 docks on one menin-bearing KMT2A complex, needing
both partners as the structure shows. The ternary then binds one
H3K36me3 tail equivalent and leaves it intact on release. Docked
and tethered forms keep the plain K4 transfer scale.

What limits. PSIP1 is the limiting partner: it is absent unless
supplied. With it, menin-bearing complex is drawn away from HCF-1
docking, and tethered K36me3 is withheld from KDM4 erasure and
other K36me3 readers, so the mark persists longer where MLL1 sits.
K36me3 itself starts at zero and limits the tether until its
writers supply it. Count each unit in the KMT2A, menin and PSIP1
totals, and tethered tails in the K36me3 total.

Assumed. K36me3 stands for the di- and trimethyl forms the PWWP
domain reads. HCF-1-bearing complex is given no PSIP1 contact, a
simplification, not evidence of exclusion. Docked forms escape
first-order loss for their stay. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions.l04_kmt2a_men1_hcfc1 import DockedK4Transfer, with_menin
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_kdm4a import me3 as k36me3
from runs.contributions.l07_kmt2a import me0, me1, me2, sah, sam
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PsipDocking(BAF45Binding):
    source = (
        "R-HSA-9818954, PMID 18598942, PMID 22327296. One PSIP1 per "
        "menin-bearing complex. Assume 1/(U T) contact and 2 T residence."
    )


class K36Tether(BAF45Binding):
    source = (
        "PMID 23508102 for H3K36me reading by Psip1. One tail equivalent "
        "per ternary. Assume 1/(U T) contact and 2 T residence. The mark "
        "returns unchanged."
    )


psip1, docked, tethered = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_psip1", "kmt2a_complex_men1_psip1", "h3k36_me3_psip1_men1_kmt2a_complex",
))
parts: tuple[Component, ...] = (
    synthesis(psip1, 0 * U / T, source="Optional nuclear PSIP1 supply. Its expression is unknown, not zero."),
    degradation(psip1, 0.1 / T, source="Assume 10 T free lifetime as for other nuclear adaptors."),
    RemodelerAccess(pool=psip1).named("l04_psip1_access"),
    PsipDocking(scaffold=with_menin, partner=psip1, assembled=docked).named("l04_kmt2a_men1_psip1_docking"),
    # PSIP1 release and the K36me3 tether both draw the ternary. The
    # menin-bearing complex and K36me3 keep their one policy each in
    # l04_kmt2a_men1_hcfc1 and l07_kdm4b.
    RemodelerAccess(pool=docked).named("l04_kmt2a_men1_psip1_access"),
    K36Tether(scaffold=k36me3, partner=docked, assembled=tethered).named("l04_kmt2a_psip1_k36me3_tether"),
    *(DockedK4Transfer(enzyme=enzyme, substrate=before, product=after, donor=sam, spent=sah,
                       opened=ac.opened, closed=ac.closed).named(f"l04_{tag}_write_{label}")
      for tag, enzyme in (("kmt2a_men1_psip1", docked), ("kmt2a_psip1_k36me3", tethered))
      for label, before, after in (("me1", me0, me1), ("me2", me1, me2))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
