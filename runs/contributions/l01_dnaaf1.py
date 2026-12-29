"""PMC2795801, human respiratory cilia. DNAAF1 dependence of
axonemal DNAH5 motivates an effective cytosolic readiness step.
R-HSA-9982764 supplies the existing CFAP298 encounter. Its use as
a proxy for local assembly capacity is an assumption. No direct
DNAH5 binding or specific folding chemistry inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l12_cfap298 import pair
from runs.contributions.l12_shulin import h5
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OuterChainAvailability(Component):
    source = (
        "Assign the unresolved outer-arm assembly delay to the common "
        "DNAH5 input. Assume other chaperones permissive and one T at "
        "unit encounter abundance, matching DNAAF1:CFAP298 residence. "
        "Retain both factors for reuse or basal recruitment."
    )
    encounter: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    completion = parameter(1 / (U * T), nonnegative=True)
    mature = flow(source=pending, target=ready, rate=completion * encounter * pending,
                  publish_total=True)


# Replace a folded pulse with pending chains. At fixed CFAP298 vary
# IFT88 occupancy and compare DNAH9 and DNAH11 arm production. Count
# one DNAH5 per pending chain, folded chain, core or downstream arm.
pending = cell.stock(cytosol, "preassembly_dnah5", U)
parts: tuple[Component, ...] = (OuterChainAvailability(encounter=pair, pending=pending, ready=h5),)
start: dict[Stock, Quantity] = {pending: 0 * U}
