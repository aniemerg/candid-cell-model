"""eLife 74538 Figs 2 and 5, FHIP1B associates with HOOK1/3
and binds active Rab5. Assume the HOOK3 1:2:1 architecture (8QAT)
also for HOOK1 without requiring direct FHIP1B:HOOK1 binding.
Compare KIF1C capture and FHIP1A assembly at fixed Rab5 cargo.
Keep the adaptor intact over repeated trips. Both forms retain one
FTS, one FHIP1B and one HOOK1 dimer. Loaded adds a cargo and motor pair.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share,
)
from runs.contributions import l09_aktip as assembly
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_fhf import HookLoading, cargo, arrived, dynein, dynactin, atp_c, adp_c
from runs.contributions.l11_fhip1b import pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EarlyEndosomeLoading(HookLoading):
    source = (
        "Use the same Rab5-positive pulse as l11_fhip1b. Assume HOOK1 "
        "supports dynein recruitment without KIF1C priming. Borrow "
        "FHIP1A 1/(U^3 T) loading and 2/T allocation."
    )


class EarlyEndosomeArrival(Component):
    source = "Borrow FHF 1/(U T) passage and one effective ATP per delivery."
    occupied: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    travel = parameter(1 / (U * T), nonnegative=True)
    release = cycle(rate=travel * occupied * atp,
                    per_cycle=[move(1, occupied, target), form(1, adaptor), form(1, motor),
                               form(1, scaffold), move(1, atp, adp), form(1, pi)], publish_extent=True)


hook = next(s for s in assembly.start if s.key.endswith(".available_hook1_dimer"))
active = cell.stock(cytosol, "fts_fhip1b_hook1", U)
loaded = cell.stock(cytosol, "fts_fhip1b_hook1_motor_cargo", U)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    assembly.HookCommitment(core=pair, adaptor=hook, active=active).named("hook1_fhip1b_commitment"),
    EarlyEndosomeLoading(cargo=cargo, adaptor=active, motor=dynein, scaffold=dynactin, occupied=loaded),
    EarlyEndosomeArrival(occupied=loaded, adaptor=active, motor=dynein, scaffold=dynactin,
                         target=arrived, atp=atp_c, adp=adp_c, pi=phosphate_c),
    SharedDraw(pool=hook).named("cytosol_available_hook1_dimer_shared_draw"),
)
start: dict[Stock, Quantity] = {active: 0 * U, loaded: 0 * U}
