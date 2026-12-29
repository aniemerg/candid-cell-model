"""Human-GEM MAR03273 P33121. Resolve cytosol-facing activation
as in l03_linoleate_cpt. Mitochondrial delivery uses the existing
palmitoleoyl shuttle. Select the free 9Z C16:1 released by NOTUM
and allow exchange only for the unesterified acid.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_notum import released
from runs.contributions.l03_linoleate_cpt import LongAcidActivation, ligase, cyt_coa, atp_c, amp, ppi
from runs.contributions.l03_porcn import donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FreeMonoenePassage(Component):
    source = (
        "Borrow l08_fabp1 effective palmitate permeability at equal "
        "accessible volumes. Ignore binding and aggregation here."
    )
    bath: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    passage = parameter(0.5 / T, nonnegative=True)
    uptake = flow(source=bath, target=free, rate=passage * bath, publish_total=True)
    release = flow(source=free, target=bath, rate=passage * free, publish_total=True)


acid = cell.stock(cytosol, "palmitoleate", U)
parts: tuple[Component, ...] = (
    FreeMonoenePassage(bath=released, free=acid),
    Access(pool=acid).named("cytosolic_palmitoleate_access"),
    LongAcidActivation(enzyme=ligase, acid=acid, free=cyt_coa, acyl=donor,
                       atp=atp_c, amp=amp, ppi=ppi).named("acsl1_palmitoleate"),
)
# Reusing a single chain for PORCN costs another ATP to AMP plus PPi.
# GPAT4 and CPT1 can intercept the chain after activation.
start: dict[Stock, Quantity] = {acid: 0 * U}
