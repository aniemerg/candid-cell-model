"""Q99832. Optional cytosolic CCT7 message pulse.

PMID 37625406 supports early assembly into the 7-5-2-4 hemisphere.
Use the existing CCT7 chain and paired intermediate. No standalone
GTP or ATP use by an isolated subunit. The tubulin folding cycle
already counts eight nucleotide exchanges per occupied ring.

PMID 29449567 Data 2 row 752 reports CCT7 half-lives 156.491 and
175.657 h in non-dividing human hepatocytes. This whole-protein
measurement cannot identify free chain lifetime and T has no calibrated
hour mapping. Use the existing early partner loss scale instead.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import translation as tr
from runs.contributions.l01_cct4 import seven
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ChainAllocation(Component):
    source = (
        "Allow two free chain equivalents per T for assembly and loss, "
        "matching l01_cct4. Assume translated chains become ADP-loaded "
        "before joining the free cohort. Buffer initial nucleotide."
    )
    free: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)


message = cell.stock(cytosol, "cct7_mrna", U)
inactive = cell.stock(cytosol, "cct7_inactive_mrna", U)
engaged = cell.stock(cytosol, "cct7_ribosomes", U)
supply = tr.Translation(message=message, free=tr.free, engaged=engaged, product=seven).named("translate_cct7")
decay = tr.MessageDecay(message=message, inactive=inactive).named("cct7_decay")
parts: tuple[Component, ...] = (
    supply, decay, ChainAllocation(free=seven),
    degradation(seven, 0.05 / T, source="Borrow 20 T free CCT4 lifetime. Protect paired CCT7."),
)
# Compare equal chain pulses and translating message with prepacked sets
# absent. Count one chain per free, paired, core and eventual ring slot.
start: dict[Stock, Quantity] = {message: 0 * U, inactive: 0 * U, engaged: 0 * U}
