"""Compare cAMP retention and GUK1-mediated GMP recovery at equal
calmodulin input. Count one repaired calmodulin and four Ca per
activated site. Supply only a soluble cardiac fraction here.
"""
from cellmodel import Component, Quantity, Stock, U, T
from runs.contributions import l08_pde1b as b
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CardiacPde(b.PdeOneB):
    source = (
        "Q14123 PMID 8557689 recombinant human PDE1C Km 0.6 uM "
        "cGMP and 0.3 uM cAMP at 1 uM/U. PMID 17726023 soluble "
        "human cardiac PDE1C1 hydrolyzes both. Use recombinant values "
        "as proxies, not tissue estimates. Borrow PDE1B competitive "
        "occupancy, 1/T maximal turnover per site and 2 T CaM dwell. "
        "Buffered water and metals. No lysosomal substrate exchange."
    )


free = cell.stock(cytosol, "available_pde1c", U)
active = cell.stock(cytosol, "pde1c_ca4_cam", U)
parts: tuple[Component, ...] = (
    CardiacPde(available=free, active=active, ca=b.calcium, cam=b.repaired,
               guanyl=b.cgmp, adenyl=b.camp, gmp=b.gmp, amp=b.amp, kg=0.6 * U, ka=0.3 * U),
    Access(pool=free).named("pde1c_access"),
    synthesis(free, 0 * U / T, source="Optional cardiac PDE1C input."),
    degradation(free, 0.05 / T, source="Borrow free PDE1B lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U}
