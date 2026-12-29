"""Q8N6L0, conditional meiotic envelope. PMID 33393904, recombinant
SUN1:KASH5 6:6 structure. PMC9242646 supports direct dynein binding
and processive motility with dynactin. Track engagement and work only,
without inferring a chromosome displacement or telomere attachment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dynactin import dynein, dynactin, atp_c, adp_c
from runs.contributions.l12_linc import LincAssembly, sun
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MeioticNode(LincAssembly):
    source = (
        "Use KASH5 in the KASH partner input. Borrow l12_linc stable "
        "assembly at 0.8/(U T) per pair of six-subunit sets."
    )


class MeioticRecruitment(Component):
    source = (
        "Assume one simultaneous dynein-dynactin unit per node, "
        "permissive accessory factors, 1 T unit capture and 2 T "
        "residence as for cortical NuMA. Use l12_kif5c track response "
        "and ATP budget for one effective run. Allow repeated runs."
    )
    node: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    on = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    engage = cycle(rate=on * node * motor * scaffold,
                   per_cycle=[move(1, node, occupied), spend(1, motor), spend(1, scaffold)])
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, node), form(1, motor), form(1, scaffold)])
    work = cycle(rate=travel * occupied * atp * tracks / (1 * U + tracks),
                 per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True)


kash5 = cell.stock(cytosol, "envelope_kash5", U)
node = cell.stock(cytosol, "sun1_kash5", U)
occupied = cell.stock(cytosol, "sun1_kash5_dynein_dynactin", U)
parts: tuple[Component, ...] = (
    Access(pool=sun).named("envelope_sun1_access"),
    MeioticNode(sun=sun, syne=kash5, nodes=node),
    MeioticRecruitment(node=node, motor=dynein, scaffold=dynactin, occupied=occupied,
                       tracks=polymer, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
# At equal dynein compare BICD2 activation. Count six SUN1 in each
# assembled envelope node, and bound motors with the shared free pool.
start: dict[Stock, Quantity] = {kash5: 0 * U, node: 0 * U, occupied: 0 * U}
