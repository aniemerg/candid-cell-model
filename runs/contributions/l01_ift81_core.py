"""Build the basal IFT81 arm upstream of IFT88 incorporation.

PMID 23990561 supports IFT74/81 tubulin recognition. PMC4210449
and doi:10.1038/s41594-022-00905-5 motivate the conserved B1
architecture. Model the human full-complement limit of l12_ift52.
No direct IFT88 docking to isolated IFT81 is inferred. Separate
destinations compete only before commitment. In particular, never
remove the assembled tubulin sites from l08_ift81.

Replace preassembled rest with these inputs. Compare IFT88 recruitment,
tubulin transit and IFT27 entry as IFT22 varies. Count one each of
IFT74/81/22 in the intermediate and also one IFT25/27 pair from rest
through the assembled launch slot. Buffer bound guanine nucleotides.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_ift25 import pair
from runs.contributions.l08_ift81 import ift74, ift81
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ift52 import CoreJoin, rest
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BasalArm(Component):
    source = (
        "Assume stable commitment of one 74/81 pair with one IFT22 "
        "before 25/27 docking, borrowing 1 T at unit inputs from "
        "the IFT52 branch. Do not require this assembly order in vivo."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    arm: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(rate=encounter * first * second * small,
                 per_cycle=[move(1, small, arm), spend(1, first), spend(1, second)],
                 publish_extent=True)


ift22 = cell.stock(cytosol, "basal_ift22", U)
arm = cell.stock(cytosol, "basal_ift81_74_22", U)
parts: tuple[Component, ...] = (
    BasalArm(first=ift74, second=ift81, small=ift22, arm=arm),
    CoreJoin(b1=arm, b2=pair, ready=rest).named("join_basal_ift25_27"),
    Access(pool=ift74).named("unpaired_ift74_access"),
    Access(pool=ift81).named("unpaired_ift81_access"),
    Access(pool=pair).named("ift25_27_entry_access"),
)
start: dict[Stock, Quantity] = {ift22: 0 * U, arm: 0 * U}
