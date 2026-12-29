"""For a prephosphorylated growth-factor pulse set capture.binding
to 1/(U T). At fixed CUL7 compare ARF6-GGA3 docking and tagged IRS1.
Count one scaffold in bound, tagged, busy and peptide equivalents,
plus one ligase in bound. Docked scaffold remains protected.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_fbxw8 import Recognition, donor, ligase
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l11_tbc1d3 import scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScaffoldSelection(Recognition):
    source = (
        "Q8IZP1 PMID 23029530 cellular growth-factor response and "
        "phosphorylation-sensitive Fbw8 recruitment in vitro. Only "
        "enable for primed, degradation-accessible free TBC1D3. "
        "Priming precedes the pulse. Borrow IRS1 capture, 0.5/T "
        "escape and 1/(U T) transfer with one ubiquitin package. "
        "Assume direct proteasome access of soluble tagged material."
    )


bound, tagged, busy, products = stocks = tuple(cell.stock(cytosol, name, U) for name in (
    "cul7_fbxw8_tbc1d3", "tagged_tbc1d3", "proteasome_tbc1d3", "tbc1d3_peptide_equivalents"))
capture = ScaffoldSelection(free=ligase, client=scaffold, complexed=bound, donor=donor,
                            tagged=tagged, binding=0 / (U * T))
parts: tuple[Component, ...] = (
    capture, Access(pool=scaffold).named("free_tbc1d3_access"),
    Access(pool=bound).named("cul7_tbc1d3_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_tbc1d3"),
    Process(bound=busy, free=free, products=products).named("process_tbc1d3"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
