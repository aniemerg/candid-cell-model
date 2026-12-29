"""Q2M1P5. He et al. doi:10.1038/ncb2988 report mammalian tip
localization and slower microtubule growth with recombinant Kif7.
Model end binding without directed walking. Resolve one possible
terminal addition beyond each supplied seed, a disjoint extension
of the primary cilium outside the SAXO1 shaft maintenance pool.
No cilium length calibration, catastrophe or GLI trafficking inferred.

With equal seed and IFT cargo input vary available KIF7 and compare
tubulin spared for l06_ift74 repair. Count one additional dimer per
completed end, one KIF7 binding unit per occupied end and one end
throughout. Buffer tubulin nucleotide as in l06_ift74.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ift74 import cargo
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class EndOccupancy(Component):
    source = __doc__
    tip: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    # Match shaft repair at unit free ends. Assume half speed at
    # occupied ends, releasing KIF7 on advance. Reversible 1 T
    # encounters and residence are illustrative.
    limit = parameter(2 / T, nonnegative=True)
    access = share(tip, capacity=limit * tip, grant=proportional)
    choice = share(capped, capacity=limit * capped, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    growth = parameter(1 / (U * T), nonnegative=True)
    residual = parameter(0.5, within=(0, 1))
    bind = cycle(rate=binding * tip * motor, per_cycle=[move(1, tip, capped), spend(1, motor)])
    depart = cycle(rate=release * capped, per_cycle=[move(1, capped, tip), form(1, motor)])
    fast = cycle(rate=growth * tip * cargo, per_cycle=[move(1, tip, extended), spend(1, cargo)],
                 publish_extent=True)
    slow = cycle(rate=growth * residual * capped * cargo,
                 per_cycle=[move(1, capped, extended), spend(1, cargo), form(1, motor)], publish_extent=True)


tip, motor, capped, extended = (
    cell.stock(cilium, name, U) for name in (
        "primary_cilium_extension_sites", "tip_kif7", "kif7_end_contact", "extended_primary_tip_sites",
    )
)
parts: tuple[Component, ...] = (
    EndOccupancy(tip=tip, motor=motor, capped=capped, cargo=cargo, extended=extended),
    # End binding and SUFU-GLI docking (l02_kif7_sufu) both draw on tip KIF7.
    Access(pool=motor).named("tip_kif7_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tip, motor, capped, extended)}
