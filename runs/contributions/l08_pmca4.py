"""P23634 RHEA:18105. Surface PMCA4b, distinct from PMCA4a.
Caride et al., JBC (1999), PII S0021925819534512, report activation
half-time about one minute at 235 nM calmodulin and 0.5 µM calcium,
with dissociation taking tens of minutes. Borrow only a slow reversal
ratio (1:20). No conversion from minutes or hepatocyte protein hours.

Compare SERCA uptake during a calcium pulse at matched surface PMCA4b
with either resting or activated initial sites. Count both states and
retired units. One calcium returns to bath per ATP converted to ADP
and Pi. Assume buffered proton handling, water and permissive partners.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_pmca1 import NeuroplastinPump, calcium, bath, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Pmca4Activation(Component):
    source = (
        "Assume buffered calmodulin and a 1/T activation hazard at "
        "the PMCA3 synthetic calcium midpoint of 0.5 U. Allow 2/T "
        "access per form across conversion and independent retirement."
    )
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    maximum = parameter(2 / T, nonnegative=True)
    closure = parameter(0.05 / T, nonnegative=True)
    activate = flow(source=resting, target=active, rate=maximum * resting * cyt / (0.5 * U + cyt))
    reset = flow(source=active, target=resting, rate=closure * active)


class Pmca4Export(NeuroplastinPump):
    source = (
        "Borrow PMCA1 ATP midpoint and maximal turnover per active "
        "site as illustrative scales. Neglect basal autoinhibited flux."
    )


resting = cell.stock(cytosol, "surface_pmca4b_resting", U)
active = cell.stock(cytosol, "surface_pmca4b_active", U)
activation = Pmca4Activation(resting=resting, active=active, cyt=calcium)
pump = Pmca4Export(active=active, cyt=calcium, bath=bath, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    activation, pump,
    Access(pool=resting).named("pmca4_resting_access"),
    Access(pool=active).named("pmca4_active_access"),
    synthesis(resting, 0 * U / T, source="Optional surface cohort."),
    degradation(resting, 0.1 / T, source="Borrow PMCA1 mean residence of 10 T."),
    degradation(active, 0.1 / T, source="Assume equal residence after activation."),
)
start: dict[Stock, Quantity] = {resting: 0 * U, active: 0 * U}
