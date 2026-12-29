"""Compare ORP5/8 exchange after a surface PI(4,5)P2 pulse.
Include the tether in PI(4,5)P2 totals. Count PS on both leaflets.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l05_orp6 import er_ps, pm_ps
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_esyt1 import pip2, calcium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Apposition(SkaPairing):
    source = (
        "A0FGR8 PMID 23791178 and 27044890 E-Syt2 contacts sensitive "
        "to plasma membrane PIP2. Borrow E-Syt1 tether kinetics "
        "1/(U T), 0.5/T without requiring a calcium rise for tethering. "
        "One PIP2 per effective tether. Keep SAC1 cis per PMID 29461204."
    )


class PsTransfer(Component):
    source = (
        "Human E-Syt2 lipid-binding SMP dimer doi:10.1038/nature13269, "
        "calcium-dependent C2 binding to PS/PC vesicles PMID 17360437. "
        "Test PS as one transferable lipid, specificity and calcium "
        "gating of transfer assumed. Borrow E-Syt1 1 U calcium midpoint "
        "and 1/(U T) contact scale with rapid unloading, equal areas "
        "and no directional bias. No coupled PI4P or calcium consumption."
    )
    tether: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    pm: Stock = reads_amount(U)
    contact = parameter(1 / (U * T), nonnegative=True)
    outward = flow(source=er, target=pm, rate=contact * tether * er * ca / (1 * U + ca),
                   publish_total=True)
    inward = flow(source=pm, target=er, rate=contact * tether * pm * ca / (1 * U + ca),
                  publish_total=True)


free = cell.stock(cytosol, "er_esyt2", U)
tether = cell.stock(cytosol, "esyt2_pip2_contact", U)
parts: tuple[Component, ...] = (
    Apposition(first=free, second=pip2, pair=tether),
    PsTransfer(tether=tether, ca=calcium, er=er_ps, pm=pm_ps),
    Access(pool=free).named("er_esyt2_access"),
    synthesis(free, 0 * U / T, source="Optional available ER contact sites."),
    degradation(free, 0.05 / T, source="Borrow E-Syt1 20 T lifetime. Hepatocyte "
                "65.108/63.709 h half-lives PMID 29449567 Data 2 row 1515 do not set T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, tether: 0 * U}
