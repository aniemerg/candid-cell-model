"""OPM-P42858-O75385. PMID 25686248 supports HTT as a scaffold
in mammalian selective autophagy. mTORC1 supplies the inhibitory
phosphate in l09_mtor_ulk. HTT has no kinase reaction here.
Choose a p62-positive cargo pulse and assume simultaneous contacts
with a K63-bearing cluster and one resting ULK initiation complex.
Compare inhibitory S758 marking and availability of HTT for HAP1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_htt import htt
from runs.contributions.l03_sqstm1 import cluster
from runs.contributions.l09_mtor_ulk import resting
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HuntingtinProtection(Component):
    source = (
        "Assume competition for unmarked resting complex, excluding "
        "mTORC1 until scaffold release. Use 2/T at unit partners and "
        "2 T residence as in RAPTOR docking. Do not directly remove "
        "S758 or activate bulk autophagy. Return p62 cargo unchanged."
    )
    scaffold: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    ulk: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(2 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * scaffold * cargo * ulk,
                 per_cycle=[spend(1, scaffold), spend(1, cargo), spend(1, ulk), form(1, bound)],
                 publish_extent=True)
    detach = cycle(rate=release * bound,
                   per_cycle=[form(1, scaffold), form(1, cargo), form(1, ulk), spend(1, bound)])


held = cell.stock(cytosol, "htt_p62_mito_ulk1_scaffold", U)
parts: tuple[Component, ...] = (
    HuntingtinProtection(scaffold=htt, cargo=cluster, ulk=resting, bound=held),
    Access(pool=htt).named("mobile_huntingtin_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
