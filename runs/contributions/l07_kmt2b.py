"""A KMT2B branch completes K4 trimethylation with shared WRAD.

R-HSA-5244692. Use gene symbols because MLL numbering varies. PMID
23934151 supports KMT2B-dependent K4me3 in mouse ES cells. Restrict
this branch to a competent nuclear context. Do not infer same-tail
bivalency from global K27 or direct transcriptional activation.
PMID 25561738 supports a common WDR5:RBBP5:ASH2L:DPY30 module.
Lump exchange through dissociation into a reversible swap with the
existing KMT2A core, one WRAD set per catalytic subunit. No simultaneous
occupancy or claim of direct protein displacement. Only the original
assembled pool carries WRAD replacement and loss.

At 0.5 U preexisting K4me2 compare 0 and 0.5 U free KMT2B. Transfer
removes SAGA substrate and gives KDM5C substrate at one SAM per SAH.
Excess allocation to KMT2B can restrict KMT2A supply of me2. Count
both cores for WRAD and free plus bound for each catalytic subunit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions.l07_kmt2a import K4Transfer, kmt2a, me2, sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_phf8 import me3
from runs.nuclear_inventory import cell, nucleus


class WradExchange(Component):
    source = "PMID 25561738. Assume equal effective 1/(U T) reassociation in both directions."
    original: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    catalyst: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    swap = cycle(rate=exchange * original * catalyst,
                 per_cycle=[move(1, original, released), move(1, catalyst, assembled)],
                 publish_extent=True)
    restore = cycle(rate=exchange * released * assembled,
                    per_cycle=[move(1, released, original), move(1, assembled, catalyst)])


class Kmt2bCompletion(K4Transfer):
    source = "PMID 23934151. Borrow KMT2A access and 0.3/(U² T) terminal encounter, protons buffered."


free_a = cell.stock(nucleus, "wrad_free_kmt2a", U)
free_b = cell.stock(nucleus, "wrad_free_kmt2b", U)
active = cell.stock(nucleus, "assembled_kmt2b_wrad", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free_a, free_b, active)}
parts: tuple[Component, ...] = (
    WradExchange(original=kmt2a, released=free_a, catalyst=free_b, assembled=active),
    Kmt2bCompletion(enzyme=active, substrate=me2, product=me3, donor=sam, spent=sah,
                    opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=kmt2a).named("wrad_kmt2a_access"),
    RemodelerAccess(pool=free_b).named("wrad_free_kmt2b_access"),
    # WRAD return and MYC loop docking (l04_myc_kmt2b) both draw the assembled enzyme.
    RemodelerAccess(pool=active).named("assembled_kmt2b_wrad_access"),
    pt.synthesis(free_b, 0 * U / T, source="Optional KMT2B catalytic subunit pulse."),
    pt.degradation(free_b, 0.05 / T, source="Borrow KMT2A 20 T lifetime. Bound subunit protected."),
)
