"""Alternative GAS2L2 engagement of an existing polymer footprint.

Q8NHY3-1, PMID 12584248 and GO:0007026 support hGAR17
microtubule stabilization. Distinguish direct lattice engagement
from growing-end guidance through EB1 (PMID 24706950). Assume
the actin contact persists during lattice capture and no simultaneous
EB1 on this cohort. These assumptions can be relaxed independently.

Compare soluble tubulin return and EB1 recruitment with fixed
actin and varied GAS2L2. Count one GAS2L2, one polymer ACTB and
one polymer tubulin dimer in the bridge, returning all intact.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_gas2l2 import StressContact, docked
from runs.contributions.l06_ift74 import polymer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LatticeCapture(StressContact):
    source = (
        "Borrow GAS2L2 actin encounter 1/(U T) and 2 T residence. "
        "Mask the occupied dimer from shortening until release. "
        "Use the existing actin-docked and polymer allocations."
    )


bridge = cell.stock(cytosol, "gas2l2_actb_protected_tubulin", U)
parts: tuple[Component, ...] = (LatticeCapture(first=docked, second=polymer, pair=bridge),)
start: dict[Stock, Quantity] = {bridge: 0 * U}
