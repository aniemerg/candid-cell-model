"""Q9ULD0 RHEA:12188, NCBI Gene 55753 EC 1.2.4.2.
Model the inferred OGDHL E1 function in an optional cohort.
Assume a common pool of accessible lipoylated DLST. Only existing
DLST transfer and DLD regeneration can release CoA thioester and NADH.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l10_dlst as ref
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlternateSuccinylation(Component):
    source = (
        "Q9ULD0. Borrow OGDH 1/(U² T) dilute coefficient with "
        "bound ThDP and buffered protons. No measured equality "
        "of catalytic efficiencies assumed."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(
        rate=activity * enzyme * substrate * empty,
        per_cycle=[spend(1, substrate), move(1, empty, loaded), form(1, gas)], publish_extent=True,
    )


active = cell.stock(matrix, "thdp_ogdhl", U)
route = AlternateSuccinylation(enzyme=active, substrate=ref.alpha_ketoglutarate, gas=ref.co2,
                               empty=ref.oxidized, loaded=ref.acylated)
# PMID 29449567 Data 2 row 3185 human hepatocytes, mean of
# 71.227 and 85.121 hours with l03_acsf2 10 min/T mapping.
loss = 0.693147 / (78.174 * 6 * T)
parts: tuple[Component, ...] = (
    route, synthesis(active, 0 * U / T, source="Optional imported active OGDHL pulse."),
    degradation(active, loss, source="Borrow gene-level hepatocyte turnover."),
)
# At fixed CoA vary OGDHL. Both E1 extents sum to net DLST releases
# plus newly occupied succinyl arms. Each consumes a C5 keto acid.
start: dict[Stock, Quantity] = {active: 0 * U}
