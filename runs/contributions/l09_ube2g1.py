"""P62253 and PMID 31868589. Human SCF reconstitution supports
extension by UBE2G1, including functional overlap with UBE2R enzymes.
Apply to the shared PER2 calibration pulse only after the initial Ub
has been attached. Compatibility with this particular client is assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_per2 import E2Exchange, ChainGrowth, chain
from runs.contributions.l09_uba1 import loaded, enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


idle = cell.stock(cytosol, "available_ube2g1", U)
charged = cell.stock(cytosol, "charged_ube2g1", U)
# Match UBE2R2 2/(U T) charging and extension coefficients to isolate
# shared E1 depletion from extra transfer capacity. Both donors release
# the correct E2 after adding one Ub to the same SCF-bound client.
parts: tuple[Component, ...] = (
    E2Exchange(donor=loaded, acceptor=idle, released=enzyme, loaded=charged).named("charge_ube2g1"),
    *(ChainGrowth(previous=chain[i], donor=charged, discharged=idle, extended=chain[i + 1])
      .named(f"ube2g1_extend_per2_{i+1}") for i in range(3)),
    *(Access(pool=chain[i]).named(f"per2_ub_{i+1}_access") for i in range(3)),
    Access(pool=idle).named("ube2g1_access"),
    Access(pool=charged).named("charged_ube2g1_access"),
    synthesis(idle, 0.025 * U / T, source="Assume supply matching UBE2R2."),
    degradation(idle, 0.1 / T, source="Borrow free UBE2R2 10 T lifetime."),
)
start: dict[Stock, Quantity] = {idle: 0.25 * U, charged: 0 * U}
