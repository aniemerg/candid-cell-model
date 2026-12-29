"""PMIDs 17956944 and 26824392. Rab binding supports efficient
Golgi targeting of INPP5B. Select Thr72-unmodified GTP-Rab8A in a
Golgi-accessible epithelial cohort. Its contribution to targeting
relative to Rab1B is unknown. Compare PI4P-dependent OSBP transfer
and PKD2 delivery at matched Rab8A with varying INPP5B.

Each recruited enzyme removes one INPP5B from the rapid Rab1B
route and holds one GTP-Rab8A until release. Each PI(4,5)P2 returns
one PI4P and one Pi. Recruitment alone spends no nucleotide.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_rabin8 import active as rab
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_inpp5b import active, bis, pip, phosphate_c, route
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RabEightRecruitment(SkaPairing):
    source = (
        "Assume 1:1 capture at 1/(U T) and 0.5/T release as for "
        "JFC1. Allow GAP access only after release. Borrow free "
        "enzyme synthesis and loss from l11_inpp5b."
    )


class RecruitedFivePhosphatase(Component):
    source = (
        "RHEA:22764. Assume the same accessible leaflet as the "
        "Rab1B branch and the same 1/(U T) activity after recruitment. "
        "Buffer water. Both catalysts act on a shared finite pulse."
    )
    localized: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    hydrolysis = cycle(rate=route.activity * localized * substrate,
                       per_cycle=[move(1, substrate, product), form(1, pi)], publish_extent=True)


bound = cell.stock(cytosol, "rab8a_gtp_inpp5b", U)
parts: tuple[Component, ...] = (
    RabEightRecruitment(first=rab, second=active, pair=bound),
    Access(pool=active).named("inpp5b_free_access"),
    Access(pool=bis).named("golgi_pi45p2_access"),
    RecruitedFivePhosphatase(localized=bound, substrate=bis, product=pip, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
