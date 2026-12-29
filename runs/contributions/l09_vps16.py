"""Q9H269. Complete the precursor consumed by l09_vps33a.
PMID 23901104 supports direct VPS16 recruitment of VPS33A.
Hunter et al., Biochem J 474:3615 (2017) report a human VPS18
VPS41 RING heterodimer. Assume its engagement masks VPS18 from
GGA3 and commits VPS41 away from LAMP2A carriers. Include free
precursor, complete tether and cargo complexes in subunit balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vps18 import enzyme
from runs.contributions.l09_vps33a import remainder
from runs.contributions.l09_vps41 import adaptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HopsPrecursor(Component):
    source = (
        "Lump VPS16 stabilization of a rapidly exchanging VPS18 VPS41 "
        "pair into one low-occupancy capture. Add one available VPS11 "
        "VPS39 pair before VPS33A. Assume stable commitment during "
        "the pulse and 1 T per step at unit inputs as in l09_vps33a. "
        "The order is illustrative."
    )
    v16: Stock = reads_amount(U)
    v18: Stock = reads_amount(U)
    v41: Stock = reads_amount(U)
    trio: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    join = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * v16 * v18 * v41,
                    per_cycle=[move(1, v16, trio), spend(1, v18), spend(1, v41)])
    assemble = cycle(rate=join * trio * pair,
                     per_cycle=[move(1, trio, precursor), spend(1, pair)], publish_extent=True)


v16 = cell.stock(cytosol, "available_vps16", U)
trio = cell.stock(cytosol, "vps16_vps18_vps41", U)
pair = cell.stock(cytosol, "vps11_vps39", U)
parts: tuple[Component, ...] = (
    HopsPrecursor(v16=v16, v18=enzyme, v41=adaptor, trio=trio, pair=pair, precursor=remainder),
    Access(pool=enzyme).named("vps18_access"),
    # HOPS precursor capture and CORVET core assembly (l11b_corvet) both
    # draw on free VPS16. The owner holds its one allocation policy.
    Access(pool=v16).named("vps16_access"),
    Access(pool=adaptor).named("vps41_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (v16, trio, pair)}
