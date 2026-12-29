"""Add a defined active beta1 receptor pulse to the beta2 comparison.

Supply resting Gs and beta-gamma as in l12_adrb2. At equal Gs input,
vary surface beta1 and compare beta2 exchange extent and total cAMP.
Both exchanges enter the same GTP-bound state with one hydrolysis owner.
Sum resting, heterotrimer and active for the Gs alpha balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions import l12_adrb2 as beta2
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetaOne(Component):
    source = (
        "P08588 rows 142973 (TAS), 143020 (IC). Human beta1-Gs complex "
        "in nanodiscs, Structure S0969212625002680. Assume the same "
        "exchange constant as beta2, with finite assembled Gs allocation. "
        "Surface stock represents a fixed ligand-occupied cohort during "
        "the pulse. Ligand binding and desensitization outside scope."
    )
    receptor: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    allocation = share(trimer, capacity=ceiling * trimer, grant=proportional)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    exchange = cycle(
        rate=activation * receptor * trimer * donor,
        per_cycle=[move(1, trimer, active), form(1, partner), move(1, donor, released)],
        publish_extent=True,
    )


class AdenylylCyclase(Component):
    source = (
        "P08588 GO:0007189 and EC 4.6.1.1. Model only Gs-stimulated "
        "production with rapid reversible effector occupancy. Assume a "
        "0.5 U midpoint, low ATP saturation and negligible Gs sequestration. "
        "Track cumulative cAMP before phosphodiesterase clearance."
    )
    enzyme: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    produce = cycle(
        rate=activity * enzyme * atp * signal / (signal + 0.5 * U),
        per_cycle=[move(1, atp, cyclic), form(1, diphosphate)], publish_extent=True,
    )


surface = cell.stock(cytosol, "active_adrb1_surface", U)
cyclase = cell.stock(cytosol, "gs_responsive_adenylyl_cyclase", U)
camp = cell.stock(cytosol, "camp", U)
signal = BetaOne(receptor=surface, trimer=beta2.trimer, active=beta2.active,
                 partner=partner, donor=gtp, released=gdp)
output = AdenylylCyclase(enzyme=cyclase, signal=beta2.active, atp=atp_c, cyclic=camp, diphosphate=ppi)
parts: tuple[Component, ...] = (
    signal, output,
    synthesis(cyclase, 0.01 * U / T, source="Effective synthesis and membrane delivery."),
    degradation(cyclase, 0.1 / T, source="Illustrative 10 T mean residence."),
)
# Low synthetic effector abundance relative to the unit Gs pulse.
start: dict[Stock, Quantity] = {surface: 0 * U, cyclase: 0.1 * U, camp: 0 * U}
