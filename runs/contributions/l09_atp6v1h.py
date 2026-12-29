"""Q9UI12. Human V-ATPase structures PMID 33065002 support
one H per holoenzyme. Gene 51606 distinguishes catalytic competence
from physical assembly. Model only the additional competent path.
Assume H precedes C1 recruitment for this cohort and remains during
C1 exchange and pump disassembly. No ATP use assigned to detached V1.
Count one H from partial onward in V1, mRAVE and pump states.
Compare proton equivalents at matched C1 and V0 with and without H.
PMID 29449567 row 445 hepatocyte half-lives 45.286 and 45.56 hours
cannot set free-H loss in T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_atp6v1c1 import partial
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class V1HRecruitment(Component):
    source = (
        "Assume one H per C-deficient scaffold and stable incorporation "
        "over the pulse. Borrow C1 encounter scale 0.5/(U T)."
    )
    scaffold: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    on = parameter(0.5 / (U * T), nonnegative=True)
    recruit = cycle(rate=on * regulator * scaffold,
                    per_cycle=[move(1, scaffold, product), spend(1, regulator)],
                    publish_extent=True)


h = cell.stock(cytosol, "free_atp6v1h", U)
scaffold = cell.stock(cytosol, "endosomal_v1_without_c_h", U)
parts: tuple[Component, ...] = (
    V1HRecruitment(scaffold=scaffold, regulator=h, product=partial),
    Access(pool=h).named("atp6v1h_access"),
    # Supply now comes from translation of the MITF-M-driven message in
    # l09_mitf_atp6v1h (R-HSA-9858916, PMID 26092939), which owns it; the
    # former zero-rate input here is removed so there is one owner.
    degradation(h, 0.1 / T, source="Borrow C1 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {h: 0 * U, scaffold: 0 * U}
