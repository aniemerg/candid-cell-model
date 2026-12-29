"""Q9P0R6 GSKIP. An anchor that brings GSK3B to PKA and lowers the
GSK3B available to its clients.

PMID 16981698 (Chou et al., Biochemistry 2006): GSKIP binds GSK3beta
and lowers its activity toward substrates. PMID 27484798 (Dema et al.,
J Biol Chem 2016, human cell lines) with the earlier AKAP work of the
same group: GSKIP binds PKA RII subunits and GSK3beta, facilitates PKA
phosphorylation of GSK3beta at inhibitory Ser9, and supports
beta-catenin signaling. Expression is broad, so a small standing
supply is assumed. Ser9 marking stays conditional on cAMP through the
active PKA of l03_pkig.

Recruited partner: one soluble GSK3B from the eligible pool of
l09_fbxo17. Second step: that pool is the kinase read by the
beta-catenin degron route of l12_apc_axin, LRP6 priming and other
clients, so held and Ser9-marked kinase is withdrawn from them and
from SCF-FBXO17 tagging. Compare degron marking at fixed GSK3B with
and without a cAMP pulse and as GSKIP varies. GSK3B is conserved over
eligible + anchored + Ser9-marked + its existing disposal states. One
ATP per mark, one phosphate returned on removal.

Absorbed or unresolved: anchored RII holoenzyme is not a separate
state. Bulk active catalytic units are read and retained, which
neglects local enrichment at the anchor and any draw on resting PKA.
PKA action on beta-catenin itself, the nuclear pool, and Ser9 marking
by other kinases are not modeled. Binding and transfer rates are
assumed model scales. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l09_fbxo17 import client as gsk3b
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GskipAnchor(Component):
    source = (
        "PMID 16981698 and PMID 27484798. Assume 1:1 docking at 1/(U T) "
        "with 2 T residence, PKA transfer at 1/(U² T) only on anchored "
        "kinase, release of the marked kinase from the anchor, and a "
        "2 T exposed mark lifetime under buffered phosphatases."
    )
    anchor: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    pka: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=binding * anchor * kinase,
                 per_cycle=[spend(1, anchor), spend(1, kinase), form(1, pair)])
    undock = cycle(rate=release * pair,
                   per_cycle=[spend(1, pair), form(1, anchor), form(1, kinase)])
    mark = cycle(rate=activity * pka * pair * atp,
                 per_cycle=[spend(1, pair), form(1, anchor), form(1, marked), move(1, atp, adp)],
                 publish_extent=True)
    erase = cycle(rate=reset * marked, per_cycle=[move(1, marked, kinase), form(1, pi)])


anchor = cell.stock(cytosol, "free_gskip", U)
pair = cell.stock(cytosol, "gskip_gsk3b", U)
# Inactive Ser9-marked kinase. Other Ser9 kinases import this stock.
marked = cell.stock(cytosol, "gsk3b_pser9", U)
parts: tuple[Component, ...] = (
    GskipAnchor(anchor=anchor, kinase=gsk3b, pair=pair, pka=pka, marked=marked,
                atp=atp_c, adp=adp_c, pi=phosphate_c).named("l05_gskip_anchor"),
    # Docking and loss draw on the free anchor; release and marking on the pair.
    Access(pool=anchor).named("l05_free_gskip_access"),
    Access(pool=pair).named("l05_gskip_gsk3b_access"),
    # The erase here and JPT1 capture (l06_jpt1) both take Ser9-marked kinase.
    Access(pool=marked).named("l05_gsk3b_pser9_access"),
    synthesis(anchor, 0.02 * U / T, source=(
        "Assumed. No Translation exists. A small standing supply for a "
        "broadly expressed anchor, below the 0.25 U reference kinase."
    )),
    degradation(anchor, 0.1 / T, source="Assume 10 T free lifetime, protected while docked."),
)
# Free anchor at its supply balance, 0.02 U/T over 0.1/T.
start: dict[Stock, Quantity] = {anchor: 0.2 * U, pair: 0 * U, marked: 0 * U}
