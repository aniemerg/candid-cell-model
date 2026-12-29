"""P61803, UniProt P39656 and PMID 31831667. Resolve subcomplex
3 upstream of the l02_rpn1 remainder. Use ER ribophorin II, distinct
from the proteasome component. Assume one of each partner per core.
Substitute individual subunit pulses for preassembled remainder and
compare CDH1 donor transfer and misfolded client presentation. Count
DAD1 from subcomplex formation through every assembled OST-A state.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_rpn1 import remainder
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OstSubcomplexThree(Component):
    source = (
        "Pool association of three accessory subunits at 1/(U² T) "
        "without resolving order. Assume stable docking with STT3A-OST4 "
        "at 1/(U T) before the existing DC2 and KCP2 steps."
    )
    dad1: Stock = reads_amount(U)
    ddost: Stock = reads_amount(U)
    rpn2: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    assemble = parameter(1 / (U * U * T), nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    build = cycle(rate=assemble * dad1 * ddost * rpn2,
                  per_cycle=[move(1, dad1, module), spend(1, ddost), spend(1, rpn2)])
    join = cycle(rate=bind * module * catalytic,
                 per_cycle=[move(1, module, product), spend(1, catalytic)], publish_extent=True)


dad1, ddost, rpn2, assembled, pair = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_dad1", "er_ddost", "er_rpn2", "er_rpn2_dad1_ost48", "er_stt3a_ost4",
))
parts: tuple[Component, ...] = (
    OstSubcomplexThree(dad1=dad1, ddost=ddost, rpn2=rpn2, module=assembled,
                       catalytic=pair, product=remainder),
    *(part for label, subunit in (("dad1", dad1), ("ddost", ddost), ("rpn2", rpn2)) for part in (
        Access(pool=subunit).named("ost_" + label + "_access"),
        synthesis(subunit, 0 * U / T, source="Optional ER membrane delivery."),
        degradation(subunit, 0.05 / T, source="Borrow free RPN1 20 T lifetime."),
    )),
)
# PMID 29449567 DAD1 hepatocyte half-lives 185.685 and 184.896 h
# include assembled protein and do not determine free loss.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
