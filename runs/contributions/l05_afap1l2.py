"""Q8N4X5 AFAP1L2 (XB130). A Src-marked adaptor that docks class IA
PI3K.

PMID 17412687 (Xu et al., J Biol Chem 2007, human cell lines): XB130
associates with c-Src, is tyrosine phosphorylated with it and raises
Src-dependent transcriptional readouts. PMID 18844995 (Lodyga et al.,
Oncogene 2009, thyroid cells): a phosphorylated amino-terminal
tyrosine motif binds the p85alpha SH2 domains, and XB130 loss lowers
AKT phosphorylation. XB130 is tissue restricted, so its supply is off
by default, and marking needs the translated conventional SRC that
l02_dok6 owns.

Recruited partner: one preformed p85alpha-p110 from the mobile pool
shared with TEK, PDGFRA, IRS and GAB1 sites. Second step: the docked
kinase converts shared PI(4,5)P2 to surface PI(3,4,5)P3. Compare
mobile PI3K left for IRS2 and PIP3 formed at fixed SRC as XB130
varies. XB130 is conserved over idle + marked + docked + first-order
loss. One ATP per mark and per lipid, one phosphate returned per
mark removed.

Not resolved: the gain in Src activity on binding. The SRC stock read
here is already the signaling-competent fraction and is retained as
catalyst, so no extra activity toward DOK6 is assigned. The RET/PTC
input of PMID 18844995, a pathological fusion, is left out. Rates
are borrowed model scales. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_dok6 import src
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_tek import path, pip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_pdgfra import EffectorBinding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Xb130Signal(Component):
    source = (
        "PMID 17412687 and PMID 18844995. One representative tyrosine "
        "mark. Borrow the Src to DOK6 transfer scale 1/(U² T), assume "
        "2 T exposed mark lifetime under buffered phosphatases, and "
        "the TEK lipid kinase coefficient for the docked p110."
    )
    kinase: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    marking = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    prime = cycle(rate=marking * kinase * idle * atp,
                  per_cycle=[move(1, idle, marked), move(1, atp, adp)], publish_extent=True)
    erase = cycle(rate=reset * marked, per_cycle=[move(1, marked, idle), form(1, pi)])
    signal = cycle(rate=path.conversion * complexed * lipid * atp,
                   per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


class Xb130Docking(EffectorBinding):
    source = (
        "PMID 18844995 p85alpha SH2 binding. Assume one PI3K per marked "
        "XB130 and a mark protected while docked. Borrow PDGFRA docking "
        "at 1/(U T) and 2 T residence."
    )


idle, marked, bound = stocks = tuple(
    cell.stock(cytosol, label, U)
    for label in ("free_afap1l2", "tyrosine_marked_afap1l2", "afap1l2_p85alpha_p110")
)
parts: tuple[Component, ...] = (
    Xb130Signal(kinase=src, idle=idle, marked=marked, complexed=bound, lipid=pip2,
                product=pip3, atp=atp_c, adp=adp_c, pi=phosphate_c).named("l05_afap1l2_signal"),
    Xb130Docking(site=marked, free=free, bound=bound).named("l05_afap1l2_pi3k_docking"),
    # Marking and loss draw on idle; mark removal and docking on marked.
    Access(pool=idle).named("l05_free_afap1l2_access"),
    Access(pool=marked).named("l05_marked_afap1l2_access"),
    synthesis(idle, 0 * U / T, source=(
        "Assumed. No Translation exists. Off by default, following "
        "tissue-restricted expression."
    )),
    degradation(idle, 0.05 / T, source="Assume 20 T free adaptor lifetime, as for free DOK6."),
)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in stocks}
