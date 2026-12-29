"""Vary ADCY4 at fixed activated Gs pulse. Compare cAMP and
beta-gamma available for Go and Gs reassembly. Count one dimer per
occupied cyclase and one PPi per newly cyclized ATP. Keep ADCY2
and calcium-responsive ADCY1 separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_adcy2 import partner, camp, ppi, atp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_adrb2 import active as gs
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TypeFourCyclase(Component):
    source = (
        "Q8NFM4 RHEA:15389, PMID 1946437 type IV synergy between Gs "
        "and beta-gamma. Assume 1:1 dimer capture with 2 T dwell and "
        "0.5 U dissociation scale, including before Gs activation. "
        "Assume fast Gs sampling with ADCY2 half-scale and twofold "
        "potentiation once occupied. Buffer Mg, omit basal flux."
    )
    free: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    output: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    gain = parameter(2, nonnegative=True)
    bind = cycle(rate=binding * free * dimer,
                 per_cycle=[move(1, free, occupied), spend(1, dimer)])
    detach = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, free), form(1, dimer)])
    produce = cycle(rate=activity * (free + gain * occupied) * atp * signal / (0.5 * U + signal),
                    per_cycle=[move(1, atp, output), form(1, ppi)], publish_extent=True)


active = cell.stock(cytosol, "surface_adcy4", U)
bound = cell.stock(cytosol, "adcy4_beta_gamma", U)
parts: tuple[Component, ...] = (
    TypeFourCyclase(free=active, dimer=partner, occupied=bound, signal=gs, atp=atp_c, output=camp, ppi=ppi),
    Access(pool=active).named("adcy4_access"),
    synthesis(active, 0 * U / T, source="Optional surface ADCY4 input."),
    degradation(active, 0.1 / T, source="Assume ADCY2 lifetime with bound protection."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}
