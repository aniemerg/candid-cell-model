"""Q6KCM7 RHEA:65840 PMID 34346195. Follow a Ca-responsive
APC3 cohort, with alternative N-terminal forms excluded (PMID
15054102). Select net inward MgATP exchange for matrix phosphate
during the same pulse as APC1 and APC2. No calcium translocation.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l03_slc25a24 as apc
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThirdCarrier(apc.MgATPImport):
    source = (
        "Q6KCM7. Borrow APC1 MgATP and Pi apparent midpoints of "
        "0.2 and 1.64 U at 1 mM/U, synthetic unit Ca midpoint "
        "and 1/T turnover. No isoform-specific affinity inferred."
    )


active = cell.stock(matrix, "active_slc25a25", U)
route = ThirdCarrier(carrier=active, ca=apc.calcium, external_mg=apc.mg_in,
                     internal_mg=apc.mg, external_atp=apc.atp_c, internal_atp=apc.atp_m,
                     external_pi=apc.phosphate_c, internal_pi=apc.phosphate)
parts: tuple[Component, ...] = (
    route, synthesis(active, 0 * U / T, source="Optional imported APC3 pulse."),
    degradation(active, 0.05 / T, source="Borrow APC2 lifetime of 20 T."),
)
# Compare THG1L guanylation under fixed GTP and initial calcium.
# Each exchange supplies both ATP and Mg while removing one Pi.
start: dict[Stock, Quantity] = {active: 0 * U}
