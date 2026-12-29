"""CPX-1751 inferred roster P12107(2) and P05997(1). The V/XI
entry in doi:10.3390/ijms262010134 supports the hybrid composition.
Follow preprocessed chains. Trimer total includes all coat and Golgi
states and cannot exceed either half initial COL11A1 or initial COL5A2.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HybridAssembly(Component):
    source = (
        "Use pair availability proportional to squared alpha1(XI) and "
        "linear alpha2(V) availability. Set initial flux to 0.5 U/T at "
        "2 U and 1 U respectively, matching l10_col28 folding timescale. "
        "Omit intracellular trimer dissociation and post-Golgi processing."
    )
    xi: Stock = reads_amount(U)
    v: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    folding = parameter(0.125 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=folding * xi * xi * v,
                     per_cycle=[spend(2, xi), spend(1, v), form(1, assembled)],
                     publish_extent=True)


xi = cell.stock(cytosol, "er_col11a1", U)
v = cell.stock(cytosol, "er_col5a2", U)
trimer, loaded, outbound, golgi = (
    cell.stock(cytosol, "cpx1751_" + stage, U) for stage in ("er", "loaded", "outbound", "golgi")
)
assembly = HybridAssembly(xi=xi, v=v, assembled=trimer)
transport = coat.Budding(cargo=trimer, capacity=coat.free, loaded=loaded,
                         outbound=outbound, arrived=golgi).named("cpx1751_export")
parts: tuple[Component, ...] = (assembly, transport)
# No extra cohort until both chains are supplied.
start: dict[Stock, Quantity] = {s: 0 * U for s in (xi, v, trimer, loaded, outbound, golgi)}
