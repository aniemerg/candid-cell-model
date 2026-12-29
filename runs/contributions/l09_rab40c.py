"""RAB40C switches CRL5 access to a PP6-associated ANKRD28 cohort.

Q96S21. PMID 35512830 supports RAB40C–CUL5-dependent ANKRD28
ubiquitination and lysosomal loss in human cells. Assume tagged
subunit release from buffered PP6 partners, then effective receptor
clustering into the shared LC3 pathway. This delivery route is a
hypothesis. Compare phagophore PE consumption at fixed CUL5 input.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l09_rab40b import Rab40Cycle, active, gtp, gdp, phosphate_c, donor
from runs.contributions.l09_phagophore import cargo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Rab40cRegulation(Component):
    source = (
        "PMID 29156729 supports DAB2IP GAP activity in lipid droplet "
        "studies. Assume access here and an extra basal turnover at "
        "1 U GAP. Use 1 T clustering at one tagged subunit per packet."
    )
    gap: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    clustered: Stock = reads_amount(U)
    stimulation = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    accelerate = cycle(rate=stimulation * gap * loaded,
                       per_cycle=[move(1, loaded, idle), form(1, gdp), form(1, pi)],
                       publish_extent=True)
    cluster = flow(source=tagged, target=clustered, rate=delivery * tagged, publish_total=True)


idle = cell.stock(cytosol, "exchange_ready_rab40c", U)
loaded = cell.stock(cytosol, "rab40c_gtp", U)
gap = cell.stock(cytosol, "active_dab2ip", U)
client = cell.stock(cytosol, "accessible_ankrd28", U)
marked = cell.stock(cytosol, "ubiquitinated_ankrd28", U)
# Borrow RAB40B GTP gating and basal hydrolysis. Loaded counts
# once in RAB40C and guanine totals. Follow client until convergence.
route = Rab40Cycle(idle=idle, loaded=loaded, gtp=gtp, gdp=gdp, pi=phosphate_c,
                   ligase=active, client=client, donor=donor, marked=marked).named("rab40c_cycle")
control = Rab40cRegulation(gap=gap, loaded=loaded, idle=idle, gdp=gdp, pi=phosphate_c,
                           tagged=marked, clustered=cargo)
parts: tuple[Component, ...] = (
    route, control, Access(pool=loaded).named("rab40c_gtp_access"),
    Access(pool=idle).named("rab40c_access"),
    *(synthesis(s, 0 * U / T, source="Optional local cohort.") for s in (idle, gap)),
    *(degradation(s, 0.1 / T, source="Borrow idle RAB40B lifetime of 10 T.") for s in (idle, gap)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (idle, loaded, gap, client, marked)}
