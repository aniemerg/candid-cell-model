"""UPB-O94811-P53667. Active LIMK1 phosphorylates TPPP and switches it off.

PMID 18028908 (Acevedo et al. 2007, Exp Cell Res 313:4091; HeLa and
NIH-3T3 cells, mouse tissues, in vitro assembly). LIMK1 binds p25
(TPPP) and phosphorylates it on serine residues in vitro and in cells.
Unphosphorylated p25 promotes microtubule assembly. Phosphorylated p25
from cells does not. The abstract names no site. PMID 22328514 (Heng
et al. 2012, J Cell Sci 125:1579; HeLa) assigns astral microtubule
control through TPPP to LIMK2 and not LIMK1, so only the LIMK1 route
of the first paper is modeled here.

Thr508-phosphorylated LIMK1 of l12_rock2 marks free TPPP of l12_tppp,
using one ATP. The marked protein leaves the free pool, so it no
longer bridges polymer footprints (l01_tppp_bundle), holds HDAC6 or
hydrolyzes GTP (l12_tppp). An unassigned phosphatase returns it with
one phosphate. The kinase is read and kept.

Another component sees fewer protected polymer pairs, more mobile
HDAC6 and less TPPP GTP use when RhoA and ROCK2, PAK or CaMKIV raise
active LIMK1. Compare bundled pairs and mobile HDAC6 across active
LIMK1 at fixed TPPP. Whether the marked form still binds HDAC6, and
the phosphatase identity, are unknown here, not zero. Bundled or
HDAC6-bound TPPP is assumed out of reach of the kinase.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_rock2 import activated
from runs.contributions.l12_tppp import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class TpppInactivation(Component):
    source = (
        "PMID 18028908, qualitative. No rate, stoichiometry or site "
        "was taken from it. One phosphate per TPPP is assumed. Borrow "
        "the l12_limk1 cofilin transfer of 1/(U² T) in active kinase, "
        "substrate and ATP, the dilute substrate limit, so cofilin "
        "and TPPP do not compete for the kinase here. Reset at "
        "0.25/T, a 4 T marked lifetime, is assumed. Water buffered."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reversal = parameter(0.25 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * plain * atp,
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=reversal * marked, per_cycle=[move(1, marked, plain), form(1, pi)])


# One marked pool for both LIM kinases. l12_tppp_limk2 feeds it too. Neither
# paper names the sites, so the two marks are not told apart.
marked = cell.stock(cytosol, "lim_kinase_phospho_tppp", U)
parts: tuple[Component, ...] = (
    TpppInactivation(kinase=activated, plain=free, marked=marked,
                     atp=atp_c, adp=adp_c, pi=phosphate_c).named("l12_tppp_limk1_phosphorylation"),
    Access(pool=marked).named("l12_limk1_phospho_tppp_access"),
    degradation(marked, 0.05 / T,
                source="Borrow the free TPPP lifetime of 20 T so the mark alone does not protect it."),
)
# Total TPPP is free, HDAC6-bound, bundled and marked. Hepatocyte TPPP,
# 1.21e4 copies per cell (PMID 35579278), is a whole-cell total in another
# cell type and sets no amount in U here. TPPP supply stays in l12_tppp.
start: dict[Stock, Quantity] = {marked: 0 * U}
