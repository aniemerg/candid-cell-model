"""Q06495 RHEA:71255. Apical renal proximal tubule pulse. Human
renal NaPi-3 expressed in oocytes (PMID 8327470), packet phosphate
Km 0.17 mM. Assume 1 U corresponds to 1 mM in the surface bath only.
Treat exchangeable external phosphate as transportable divalent Pi.

NHERF1 binding and reduced brush border abundance in deficient mice
(PMID 16987995) motivate reversible protection from surface loss. Free
NHERF1 also regulates TauT. NT5E and lipid phosphatases can supply Pi.
Imported Pi joins the existing pool available for mitochondrial uptake.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l08_taut import nherf1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BrushBorderPhosphate(Component):
    source = (
        "Assume 1:1 protection with 1 T binding at unit scaffold and "
        "2 T residence. Equal activity of retained and mobile sites. "
        "Use a 3 U Na midpoint and 0.4/T turnover for 0.1 U/T per unit "
        "carrier at both midpoints. Short inward gradient, fixed voltage."
    )
    free: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    maximum = parameter(0.4 / T, nonnegative=True)
    km = parameter(0.17 * U, within=(0.001, 1000))
    retain = cycle(rate=capture * free * adapter,
                   per_cycle=[move(1, free, held), spend(1, adapter)])
    detach = cycle(rate=release * held,
                   per_cycle=[move(1, held, free), form(1, adapter)])
    uptake = cycle(rate=maximum * (free + held) * bath / (bath + km) * no / (no + 3 * U),
                   per_cycle=[move(1, bath, pi), move(3, no, ni)], publish_extent=True)


free = cell.stock(cytosol, "apical_napi2a", U)
held = cell.stock(cytosol, "apical_napi2a_nherf1", U)
route = BrushBorderPhosphate(free=free, adapter=nherf1, held=held, bath=phosphate,
                             pi=phosphate_c, no=sodium_out, ni=sodium_in)
parts: tuple[Component, ...] = (
    route, Access(pool=nherf1).named("nherf1_access"), Access(pool=free).named("napi2a_access"),
    synthesis(free, 0 * U / T, source="Pulse surface cohort without additional insertion."),
    degradation(free, 0.1 / T, source="Borrow TauT 10 T surface lifetime for free sites."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
