"""R-HSA-8852134. PMID 24816100 E1 structures motivate distinct
adenylate and thioester states. Resolve the first loading cycle only.
UBA6 competes for free ubiquitin, while nuclear UBA1 stays separate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class E1Loading(Component):
    source = (
        "Borrow l09_uba6 1 T mean loading at unit substrates, split "
        "equally between chemical steps. Assume rapid Mg binding, "
        "0.5 T transfer at unit free E2 and no reverse flux."
    )
    enzyme: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    activation = parameter(2 / (U * U * T), nonnegative=True)
    conversion = parameter(2 / T, nonnegative=True)
    transfer = parameter(2 / (U * T), nonnegative=True)
    adenylate = cycle(rate=activation * enzyme * ub * atp,
                      per_cycle=[spend(1, enzyme), spend(1, ub), spend(1, atp),
                                 form(1, intermediate), form(1, ppi)])
    thioester = cycle(rate=conversion * intermediate,
                      per_cycle=[spend(1, intermediate), form(1, loaded), form(1, amp)])
    charge = cycle(rate=transfer * loaded * acceptor,
                   per_cycle=[spend(1, loaded), spend(1, acceptor), form(1, enzyme), form(1, charged)])


enzyme = cell.stock(cytosol, "active_uba1", U)
intermediate = cell.stock(cytosol, "uba1_ub_adenylate", U)
loaded = cell.stock(cytosol, "uba1_ub_thioester", U)
charged = cell.stock(cytosol, "charged_cytosolic_ube2d", U)
parts: tuple[Component, ...] = (
    E1Loading(enzyme=enzyme, ub=ubiquitin, atp=atp_c, amp=amp, ppi=ppi,
              intermediate=intermediate, loaded=loaded, acceptor=e2, charged=charged),
    Access(pool=enzyme).named("cytosolic_uba1_access"),
    synthesis(enzyme, 0.1 * U / T, source="Assume idle supply equal to UBA6."),
    degradation(enzyme, 0.1 / T, source="Borrow 10 T idle lifetime from UBA6."),
)
start: dict[Stock, Quantity] = {
    enzyme: 1 * U, intermediate: 0 * U, loaded: 0 * U, charged: 0 * U,
}
