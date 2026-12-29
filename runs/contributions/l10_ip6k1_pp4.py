"""R-HSA-1855193. Compare IPPK input and free phosphate across
IP6K1 loads. Supply resolved 1-PP-IP4 instead of the unresolved
l11_nudt3 pulse. DIPP1 returns Ins(1,3,4,5,6)P5. Kinase instead
retains seven phosphates on a single ring including two diphosphate
groups. Do not pool this product with 5-InsP7 or InsP8.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nudt4 import ip6k1, atp_c, adp_c, phosphate_c
from runs.contributions.l11_nudt3 import Dipp1, enzyme, product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SecondPyrophosphate(Component):
    source = (
        "Reactome R-HSA-1855193 PMID 18355727. Select cytosolic "
        "IP6K1 for 5-phosphorylation. Borrow IP6 coefficient "
        "0.5/(U² T) at low combined loads and buffered Mg."
    )
    enzyme: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * mono * atp,
                     per_cycle=[move(1, mono, bis), move(1, atp, adp)], publish_extent=True)


class OneDipp(Dipp1):
    source = "Assume 1-isomer accepted at pooled 0.5 U midpoint, 1/T turnover and low other substrates."


mono = cell.stock(cytosol, "ins_1_pp_3456_p4", U)
bis = cell.stock(cytosol, "ins_15_pp2_346_p3", U)
parts: tuple[Component, ...] = (
    SecondPyrophosphate(enzyme=ip6k1, mono=mono, bis=bis, atp=atp_c, adp=adp_c),
    OneDipp(enzyme=enzyme, substrate=mono, product=product, phosphate=phosphate_c),
    Access(pool=mono).named("ins_1_pp4_access"),
)
start: dict[Stock, Quantity] = {mono: 0 * U, bis: 0 * U}
