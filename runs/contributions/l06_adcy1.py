"""At fixed ADRB2 and PDE1B vary ADCY1 and compare PKA occupancy
after matched calcium pulses. Binding ties up four calcium and one
repaired calmodulin. Each cyclization converts ATP to cAMP and PPi.
This branch contributes only the increment above basal production.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l08_pde1b import calcium, repaired, camp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l12_adrb2 import active as gs
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoincidentCyclase(Component):
    source = (
        "Q08828 RHEA:15389 PMID 7929237 type I cyclase expressed "
        "in HEK293, roughly 3-fold calcium response and 13-fold "
        "combined with adrenergic stimulation. Use illustrative "
        "sixfold maximal gain on the increment (12/2), rapid Gs "
        "response at 1 U midpoint. Borrow PDE1B effective four-ion "
        "loading and 2 T residence. Assume 1/T turnover at unit ATP "
        "without Gs, buffered divalent ions at catalytic sites."
    )
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    cam: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    extra = parameter(5, nonnegative=True)
    activate = cycle(rate=binding * free * cam * ca,
                     per_cycle=[move(1, free, bound), spend(1, cam), spend(4, ca)])
    reset = cycle(rate=release * bound,
                  per_cycle=[move(1, bound, free), form(1, cam), form(4, ca)])
    _response = 1 + extra * signal / (1 * U + signal)
    produce = cycle(rate=activity * bound * donor * _response,
                    per_cycle=[move(1, donor, cyclic), form(1, ppi)], publish_extent=True)


free = cell.stock(cytosol, "surface_adcy1", U)
active = cell.stock(cytosol, "adcy1_ca4_cam", U)
parts: tuple[Component, ...] = (
    CoincidentCyclase(free=free, bound=active, cam=repaired, ca=calcium, signal=gs,
                      donor=atp_c, cyclic=camp, ppi=ppi),
    Access(pool=free).named("adcy1_access"),
    synthesis(free, 0 * U / T, source="Optional membrane ADCY1 input."),
    degradation(free, 0.1 / T, source="Assume 10 T free residence, protection while occupied."),
)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U}
