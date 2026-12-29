"""Q9Y4W6 RHEA:13065. Select matrix-facing inner membrane AFG3L2
homohexamers. PMC6475807 studies MrpL32 recognition by a soluble
human protease construct. Extrapolate to mature MRPL32 production
by intact hexamers, without inferring a precise processing boundary.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_mterf4 import immature
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProteolyticMaturation(Component):
    source = (
        "Use one ATP hydrolysis as a minimum bookkeeping cost per "
        "precursor, omitting additional motor cycles. Count released "
        "leader equivalents and buffer water and protons. Assume "
        "1 U ATP half response, unit-input 1/T processing at saturation "
        "and a 1 T mean assembly wait at unit scaffold."
    )
    protease: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    leader: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    # R-HSA-9839149. Assume one precursor per hexamer and 1 T capture
    # at unit input. Occupancy excludes membrane clients until cleavage.
    binding = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * protease * precursor,
                    per_cycle=[spend(1, protease), spend(1, precursor), form(1, bound)],
                    publish_extent=True)
    joining = parameter(1 / (U * T), nonnegative=True)
    process = cycle(
        rate=cleavage * bound * atp / (1 * U + atp),
        per_cycle=[spend(1, bound), form(1, protease), spend(1, atp), form(1, mature), form(1, leader),
                   form(1, adp), form(1, pi)], publish_extent=True,
    )
    join = cycle(
        rate=joining * mature * scaffold,
        per_cycle=[spend(1, mature), spend(1, scaffold), form(1, assembled)], publish_extent=True,
    )


active, precursor, mature, leader, scaffold = (
    cell.stock(matrix, name, U) for name in (
        "afg3l2_hexamer", "pre_mrpl32", "free_mrpl32", "released_mrpl32_leaders",
        "pre_lsu_lacking_mrpl32",
    )
)
bound = cell.stock(matrix, "afg3l2_bound_pre_mrpl32", U)
route = ProteolyticMaturation(bound=bound, protease=active, precursor=precursor, mature=mature, leader=leader,
                              atp=atp_m, adp=adp_m, pi=phosphate, scaffold=scaffold,
                              assembled=immature)
# PMID 29449567 Data 2 row 121, nondividing human hepatocyte
# half-lives 147.709 and 162.021 h. Borrow mean for intact hexamer
# turnover under a local 10 min/T assumption.
loss = 0.693147 / (154.865 * 6 * T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, loss * (1 * U), source="Balance unit assembled protease."),
    degradation(active, loss, source="Hepatocyte turnover proxy above."),
)
# Replace initial immature LSU with one scaffold and precursor.
# Vary active protease and compare MTERF4 delivery. Released leaders
# equal remaining free mature L32 plus cumulative incorporation.
start: dict[Stock, Quantity] = {
    bound: 0 * U, active: 1 * U, precursor: 0 * U, mature: 0 * U, leader: 0 * U, scaffold: 0 * U,
}
