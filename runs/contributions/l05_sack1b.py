"""Q5T0W9 SACK1B/FAM83B. A conditional scaffold that holds class IA
PI3K at ligand-bound EGFR.

PMID 23676467 (Cipriano et al., Oncotarget 2013, human mammary
epithelial cells with elevated FAM83B): FAM83B coprecipitates with
p85alpha and p110alpha, and raises membrane p110alpha and AKT
phosphorylation. PMID 23912460 (same group, Mol Cancer Res 2013)
reports association with EGFR. The evidence is at raised scaffold
abundance, so the default supply is off and the route needs both a
FAM83B pulse and the EGF-bound EGFR dimer of l09_egf.

Recruited partner: one preformed p85alpha-p110 equivalent from the
mobile pool shared with TEK, PDGFRA, IRS1, IRS2 and GAB1. Second
step: only the held kinase converts shared PI(4,5)P2 to the surface
PI(3,4,5)P3 read by AKT routes. Compare mobile PI3K left for IRS2
and PIP3 formed at fixed EGF as FAM83B varies. FAM83B is conserved
over idle + engaged + complexed + first-order loss; PI3K over mobile
+ every docked form. One ATP per lipid converted.

Absorbed or unresolved: the receptor is read as an occupancy-free
proxy, valid while engaged scaffold stays below the dimer amount.
Which EGFR state binds, binding of AKT and CRAF (PMID 22886302) and
PLD1 activation are not modeled. Rates are borrowed model scales.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_tek import path, pip3
from runs.contributions.l09_egf import pair, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_pdgfra import EffectorBinding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Fam83bScaffold(Component):
    source = (
        "PMID 23912460 EGFR association, PMID 23676467 PI3K binding. "
        "Assume 1 T engagement at 1 U EGF-bound dimer and 2 T residence, "
        "the l09_egf binding scales. Borrow the TEK lipid kinase "
        "coefficient for the held p110, with no gain in turnover number."
    )
    receptor: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    retreat = parameter(0.5 / T, nonnegative=True)
    engage = cycle(rate=capture * receptor * idle, per_cycle=[move(1, idle, engaged)])
    withdraw = cycle(rate=retreat * engaged, per_cycle=[move(1, engaged, idle)])
    signal = cycle(rate=path.conversion * complexed * lipid * atp,
                   per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


class Fam83bDocking(EffectorBinding):
    source = (
        "PMID 23676467. Assume one p85alpha-p110 per engaged FAM83B. "
        "Borrow PDGFRA docking at 1/(U T) and 2 T residence."
    )


idle, engaged, complexed = stocks = tuple(
    cell.stock(cytosol, label, U)
    for label in ("free_fam83b", "egfr_engaged_fam83b", "fam83b_p85alpha_p110")
)
parts: tuple[Component, ...] = (
    Fam83bScaffold(receptor=pair, idle=idle, engaged=engaged, complexed=complexed,
                   lipid=pip2, product=pip3, atp=atp_c, adp=adp_c).named("l05_fam83b_scaffold"),
    Fam83bDocking(site=engaged, free=free, bound=complexed).named("l05_fam83b_pi3k_docking"),
    # Engagement and loss draw on idle; withdrawal and docking on engaged.
    Access(pool=idle).named("l05_free_fam83b_access"),
    Access(pool=engaged).named("l05_engaged_fam83b_access"),
    synthesis(idle, 0 * U / T, source=(
        "Assumed. No Translation exists. Off by default because the "
        "binding evidence is at elevated epithelial FAM83B."
    )),
    degradation(idle, 0.05 / T, source="Assume 20 T free lifetime, as for idle IRS2 in l08_egfr_irs2."),
)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in stocks}
