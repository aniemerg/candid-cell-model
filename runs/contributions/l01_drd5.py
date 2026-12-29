"""Compare DAT uptake, D1 engagement and Gs-dependent cAMP in a D5 pulse.

Retain dopamine during exchange and count bound D5 in both balances.
Only mobile unoccupied receptor exits. Ignore constitutive activity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_adcy5 import ligand
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_gnao1 import partner
from runs.contributions.l12_adrb2 import trimer, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class D5Exchange(Component):
    source = (
        "PMID 1826762 human cloned D5 has tenfold higher dopamine affinity "
        "than D1. Assign entire ratio to escape at unchanged D1 encounter "
        "1/(U T), giving 0.1 U apparent Kd. P21918 PMID 37221270 Gs "
        "coupling. Borrow beta1 exchange 1/(U^2 T) and Gs reset owner."
    )
    receptor: Stock = reads_amount(U)
    dopamine: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.1 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * receptor * dopamine,
                 per_cycle=[move(1, receptor, bound), spend(1, dopamine)])
    leave = cycle(rate=escape * bound, per_cycle=[move(1, bound, receptor), form(1, dopamine)])
    exchange = cycle(rate=activation * bound * resting * donor,
                     per_cycle=[move(1, resting, activated), form(1, partners),
                                move(1, donor, displaced)], publish_extent=True)


surface = cell.stock(cytosol, "surface_drd5", U)
occupied = cell.stock(cytosol, "dopamine_drd5", U)
parts: tuple[Component, ...] = (
    D5Exchange(receptor=surface, dopamine=ligand, bound=occupied, resting=trimer,
               activated=active, partners=partner, donor=gtp, displaced=gdp),
    Access(pool=surface).named("drd5_access"),
    synthesis(surface, 0 * U / T, source="Optional neuronal D5 delivery."),
    degradation(surface, 0.05 / T, source="Assume free surface lifetime 20 T."),
)
start: dict[Stock, Quantity] = {surface: 0 * U, occupied: 0 * U}
