"""Route accessible H4K20me2 from single contacts into bridge substrate.

Q5VWQ0 RHEA:85907, PMC5678999 Fig 1D (mouse ROSBIN fragment
biochemistry), PMC8241091 (mouse testis). Borrow substrate preference
for an optional human germ-cell nuclear pulse. No H3 activity inferred.
Reader-bound sites are protected until dissociation. Count one H4 in
a dimethyl contact and two per L3MBTL1 bridge. Demethylation retains
one position and releases one carbon to the shared formaldehyde pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_bbox1 as carbon
from runs.contributions.l02_selenbp1 import carbon as aldehyde
from runs.contributions.l07_k20me2 import h4k20me2
from runs.contributions.l07_l3mbtl1 import h4k20me1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_maoa import oxygen
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Rsbn1Loss(Component):
    source = (
        "Borrow KDM3B 0.5/T ceiling and independent 1 U half scales. "
        "Assume buffered Fe(II) and rapid nucleocytosolic exchange."
    )
    enzyme: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    o2: Stock = reads_amount(U)
    succ: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    k = parameter(0.5 / T, nonnegative=True)
    remove = cycle(
        rate=k * enzyme * di / (1 * U + di) * keto / (1 * U + keto) * o2 / (1 * U + o2),
        per_cycle=[move(1, di, mono), move(1, keto, succ), spend(1, o2),
                   form(1, gas), form(1, released)], publish_extent=True,
    )


active = cell.stock(nucleus, "active_rsbn1", U)
parts: tuple[Component, ...] = (
    Rsbn1Loss(enzyme=active, di=h4k20me2, mono=h4k20me1, keto=carbon.keto, o2=oxygen,
              succ=carbon.succinate, gas=carbon.gas, released=aldehyde),
    RemodelerAccess(pool=h4k20me2).named("dimethyl_k20_access"),
    synthesis(active, 0 * U / T, source="Conditional RSBN1 pulse."),
    degradation(active, 0.25 / T, source="Borrow KDM3B 4 T active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
