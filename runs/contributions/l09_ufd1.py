"""Reversible recruitment of the UFD1–NPL4 heterodimer onto VCP.

CPX-137 identifiers P55072(6), Q8TAT6(1), Q92890(1), ECO:0000353.
Electron microscopy (PMC1761865) supports one heterodimer per hexamer.
Use a preformed adaptor pair as the docking species. Pre-existing active
motors remain usable when free adaptor runs low.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vcp import hexamer, motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class Recruitment(Component):
    source = (
        "CPX-137 GO:0034098. Assume 1 T pairing and docking at unit "
        "inputs, with slower exchange (5 T residence). Count the "
        "released pair as intact. PLAA-retained and PP1-engaged sets "
        "reserve their adaptors until they rejoin the active pool."
    )
    ufd1: Stock = reads_amount(U)
    npl4: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    unloaded: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(0.2 / T, nonnegative=True)
    join = cycle(rate=pairing * ufd1 * npl4,
                 per_cycle=[spend(1, ufd1), spend(1, npl4), form(1, pair)])
    dock = cycle(rate=docking * pair * unloaded,
                 per_cycle=[spend(1, pair), spend(1, unloaded), form(1, active)])
    release = cycle(rate=exchange * active,
                    per_cycle=[spend(1, active), form(1, pair), form(1, unloaded)])


ufd1 = cell.stock(cytosol, "free_ufd1", U)
npl4 = cell.stock(cytosol, "free_npl4", U)
pair = cell.stock(cytosol, "ufd1_npl4", U)
recruit = Recruitment(ufd1=ufd1, npl4=npl4, pair=pair, unloaded=hexamer, active=motor)
parts: tuple[Component, ...] = (
    recruit, Access(pool=pair).named("ufd1_npl4_access"),
    *(synthesis(s, 0.1 * U / T, source="Match VCP hexamer replacement one for one.")
      for s in (ufd1, npl4)),
)
# Only assembled motors retire via l09_vcp.loss. At fixed tagged load
# compare extraction extent after varying NPL4, counting free pair in
# both adaptor balances but never in the VCP hexamer balance.
start: dict[Stock, Quantity] = {ufd1: 0.5 * U, npl4: 0.5 * U, pair: 0 * U}
