"""Branch the late endosomal PIP4K product between OCRL and PIP4P1.

Q86T03 RHEA:25674. PMID 16365287 supports the 4-phosphatase
assignment. Supply only a competent TMEM55B pulse as local activity
is uncertain. Compare OCRL-derived PI4P at fixed PI5P and PIP4K
inputs. Both branches preserve one phosphoinositide and release one
orthophosphate, but only the 4-phosphatase regenerates PIP4K substrate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_mtmr6 import five
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_pip4k2b import bis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EndosomalFourRemoval(Component):
    source = (
        "Assume access to the same cytosol-facing lipid as OCRL, "
        "borrowing its 1 T turnover at unit active enzyme. Pool acyl "
        "species and buffer water."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    remove = cycle(rate=turnover * enzyme * substrate,
                   per_cycle=[move(1, substrate, product), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "endosomal_active_pip4p1", U)
route = EndosomalFourRemoval(enzyme=active, substrate=bis, product=five, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route, Access(pool=bis).named("late_endosomal_pi45p2_access"),
    synthesis(active, 0 * U / T, source="Optional active pulse without replacement."),
    degradation(active, 0.05 / T, source="Borrow 20 T OCRL lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
