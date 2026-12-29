"""Q01814 RHEA:18105. Non-stereociliary PMCA2b, separate from
the apical hair-cell cohort of l01_tmc1. Caride et al., PMID
11514555, 500 and 50 nM calcium pulse comparisons: 2b binds CaM
faster and releases it slower than 4b. Borrow ordering only.

At matched total pump, compare calcium clearance after previous
activation versus an initially resting surface. Include SERCA and
other PMCA fluxes. Each exported calcium costs one ATP and returns
one ADP and phosphate. No seconds to T mapping.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_pmca1 import NeuroplastinPump, calcium, bath, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PmcaTwoMemory(Component):
    source = (
        "Assume twofold faster activation and twofold slower loss of "
        "activation than PMCA4b with the same 0.5 U calcium scale. "
        "Calmodulin in excess. Preserve activated pumps during the "
        "short comparison and retire only resting sites."
    )
    basal: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    activation = parameter(4 / T, nonnegative=True)
    reset = parameter(0.025 / T, nonnegative=True)
    engage = flow(source=basal, target=primed, rate=activation * basal * ca / (0.5 * U + ca))
    release = flow(source=primed, target=basal, rate=reset * primed)


resting = cell.stock(cytosol, "surface_pmca2b_resting", U)
active = cell.stock(cytosol, "surface_pmca2b_cam_active", U)
route = PmcaTwoMemory(basal=resting, primed=active, ca=calcium)
# Borrow PMCA1 transport scales exactly as for PMCA4b. No basal transport.
pump = NeuroplastinPump(active=active, cyt=calcium, bath=bath, atp=atp_c,
                        adp=adp_c, pi=phosphate_c).named("pmca2b_export")
parts: tuple[Component, ...] = (
    route, pump, Access(pool=resting).named("pmca2b_resting_access"),
    synthesis(resting, 0 * U / T, source="Optional PMCA2b surface cohort."),
    degradation(resting, 0.1 / T, source="Borrow PMCA1 resting lifetime scale."),
)
start: dict[Stock, Quantity] = {resting: 0 * U, active: 0 * U}
