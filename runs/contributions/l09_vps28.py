"""PMID 24284069 and Reactome R-HSA-917730. Partition an
optional VPS28 pulse between two competent human ESCRT-I partner
sets before TSG101 capture. The trio states are committed partner
inventories, without claiming a stable isolated trimer or physical
order of assembly. Follow VPS36 recruitment via l11_ubap1 and
count VPS28 once per trio, tetramer and higher complex.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_mvb12a import partners as mvb
from runs.contributions.l09_spop import Assembly
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ubap1 import partners as uba
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Vps28Commitment(Assembly):
    source = (
        "One VPS28 per complementary pair equivalent. Borrow ESCRT-I "
        "unit-input association of 1/T equally for both alternatives. "
        "Committed sets persist through TSG101 release over the pulse."
    )


vps28 = cell.stock(cytosol, "available_vps28", U)
a = cell.stock(cytosol, "vps37a_ubap1_sets", U)
b = cell.stock(cytosol, "vps37b_mvb12a_sets", U)
parts: tuple[Component, ...] = (
    Access(pool=vps28).named("vps28_access"),
    Vps28Commitment(core=vps28, adaptor=a, active=uba).named("vps28_ubap1"),
    Vps28Commitment(core=vps28, adaptor=b, active=mvb).named("vps28_mvb12a"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vps28, a, b)}
