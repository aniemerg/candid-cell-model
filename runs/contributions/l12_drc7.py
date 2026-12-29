"""Q8IY82, R-HSA-9993560. PMID 31659045 maps DRC7 to the linker
in Chlamydomonas. UniProt O95995 annotates GAS8 association by
similarity. Model one DRC7 allotment on a GAS8-bearing scaffold
in the eleven-subunit human motile-cilium approximation. DRC7 is
the sole unresolved member after DRC1-6 and DRC8-11.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_drc5 import second
from runs.contributions.l01_drc11 import remaining as seven, pair
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ccdc39 import drc
from runs.nuclear_inventory import cell


class LinkerDocking(Component):
    source = (
        "Allow DRC7 docking before the DRC8/11 pair arrives, in "
        "competition with matching that pair first in l01_drc11. "
        "Order assumed. Use l01_drc5 encounter at 1 T for 1 U "
        "partners and 2 T mean dwell before commitment."
    )
    scaffold: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    proximal: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * scaffold * linker,
                 per_cycle=[move(1, scaffold, docked), spend(1, linker)])
    detach = cycle(rate=off * docked,
                   per_cycle=[move(1, docked, scaffold), form(1, linker)])
    finish = cycle(rate=capture * docked * proximal,
                   per_cycle=[move(1, docked, ready), spend(1, proximal)], publish_extent=True)


docked = cell.stock(cilium, "ndrc_scaffold_through_drc7", U)
parts: tuple[Component, ...] = (
    LinkerDocking(scaffold=second, linker=seven, docked=docked, proximal=pair, ready=drc),
    Access(pool=seven).named("drc7_access"),
    Access(pool=docked).named("drc7_scaffold_access"),
)
# Delay the proximal pair and compare DNAH7 installation. Count seven
# free, docked, matched in l01_drc5.rest, complete and installed.
start: dict[Stock, Quantity] = {docked: 0 * U}
