"""Q53G59. doi:10.1038/ncb1381 mammalian Dishevelled turnover
by CRL3-KLHL12 and PMC7333892 structural recognition work on DVL1.
Transfer family recognition to the soluble DVL3 cohort. Assume NXN
or G3BP2 binding masks access and a held client excludes PEF1-aided
SEC31 marking. Compare Wnt scaffold formation and coat use with a
conditional KLHL12 pulse. No requirement for calcium on the DVL arm.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_dvl2 import free as dvl2
from runs.contributions.l06_dvl3 import dvl3
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_pef1 import active
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DvlCapture(Recognition):
    source = (
        "One DVL per active set. Borrow FEM1A 1/(U T) capture "
        "and donor transfer, 0.5/T release. Assume one precharged "
        "package represents a degradation tag, distinct from single "
        "UBE2D charges used for monoubiquitination of the coat."
    )


held, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "klhl12_dvl3", "tagged_dvl3", "proteasome_dvl3", "dvl3_peptide_equivalents",
    )
)
# R-HSA-1504213, PMID 16547521. Select only unbound DVL2,
# competing with FZD4 and PIP5K1B recruitment. Assume equal
# intrinsic rates for DVL2 and DVL3 pending paralog comparisons.
held2, tagged2, busy2, products2 = (
    cell.stock(cytosol, key, U) for key in (
        "klhl12_dvl2", "tagged_dvl2", "proteasome_dvl2", "dvl2_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    DvlCapture(free=active, client=dvl2, complexed=held2, donor=donor, tagged=tagged2).named("capture_dvl2"),
    Access(pool=held2).named("klhl12_dvl2_access"),
    Delivery(extracted=tagged2, available=free, occupied=busy2).named("deliver_dvl2"),
    Process(bound=busy2, free=free, products=products2).named("process_dvl2"),
    DvlCapture(free=active, client=dvl3, complexed=held, donor=donor, tagged=tagged),
    Access(pool=active).named("active_klhl12_access"),
    Access(pool=held).named("klhl12_dvl3_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_dvl3"),
    Process(bound=busy, free=free, products=products).named("process_dvl3"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (held, tagged, busy, products, held2, tagged2, busy2, products2)}
