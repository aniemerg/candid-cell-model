"""P30260, PMIDs 27120157 and 27509861. Human APC/C
recruitment of CDC20 via APC3 and other subunits. Replace
the intact supply in l09_securin. MAD1-dependent assembly
competes for the same free CDC20. Initial intact APC/C is
unchanged, including its subsequent FZR1 exchange route.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_mad1l1 import cdc20
from runs.contributions.l09_securin import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class APCLoading(Component):
    source = (
        "Assume one preassembled CDC27 dimer per complementary "
        "subunit kit, then one CDC20. Count competent phosphorylated "
        "sites only. Use 1 T unit encounters and irreversible assembly "
        "over this short post-envelope-breakdown pulse."
    )
    dimer: Stock = reads_amount(U)
    kit: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    build = cycle(rate=assembly * dimer * kit,
                  per_cycle=[move(1, dimer, ready), spend(1, kit)])
    bind = cycle(rate=capture * ready * coactivator,
                 per_cycle=[move(1, ready, competent), spend(1, coactivator)], publish_extent=True)


dimer = cell.stock(cytosol, "available_cdc27_dimer", U)
kit = cell.stock(cytosol, "apc_kit_except_cdc27", U)
ready = cell.stock(cytosol, "apc_before_cdc20", U)
parts: tuple[Component, ...] = (
    APCLoading(dimer=dimer, kit=kit, ready=ready, coactivator=cdc20, competent=active),
    # One policy for the coactivator-free core, taken by CDC20 loading here,
    # by APC1 priming (l09_anapc1) and by direct Cdh1 loading (l06_apc_fzr1).
    Access(pool=ready).named("apc_before_cdc20_access"),
    *(synthesis(s, 0.1 * U / T, source="Replace 0.1 U/T intact supply with stoichiometric inputs.")
      for s in (dimer, cdc20)),
)
# The kit now arrives through l09_cdc16. Stable free subunits and a filling delay. Retirement is on assembled APC/C.
start: dict[Stock, Quantity] = {dimer: 0 * U, kit: 0 * U, ready: 0 * U}
