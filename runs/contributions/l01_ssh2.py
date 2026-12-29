"""Delay cofilin recovery until SSH2 engages existing actin filaments.

Compare the finite marked-cofilin pool seen by SSH1 after a filament
pulse at matched total SSH2 but different initial active fractions.
One dephosphorylation liberates one phosphate. Track occupied polymer
as a separate ACTB state and release it intact upon enzyme detachment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_tesk1 import cofilin, marked
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FilamentActivation(Component):
    source = (
        "Q76I76. PMID 11832213 and PMC6200939 support phosphocofilin "
        "as substrate and allosteric activation of SSH2 by F-actin. "
        "Model Ser3 explicitly. Assume negligible autoinhibited activity, "
        "one protected ACTB equivalent per attached enzyme, 1 T capture "
        "at unit polymer and 2 T residence. Borrow activated SSH1 scale "
        "of 1/T at unit cofilin and allow 2/T competing access."
    )
    enzyme: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    clients = share(substrate, capacity=ceiling * substrate, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * polymer * enzyme,
                 per_cycle=[move(1, enzyme, active), spend(1, polymer)])
    release = cycle(rate=off * active,
                    per_cycle=[move(1, active, enzyme), form(1, polymer)])
    strip = cycle(rate=turnover * active * substrate,
                  per_cycle=[move(1, substrate, product), form(1, pi)], publish_extent=True)


free = cell.stock(cytosol, "autoinhibited_ssh2", U)
bound = cell.stock(cytosol, "active_ssh2_actb", U)
route = FilamentActivation(enzyme=free, polymer=filament, active=bound,
                           substrate=marked, product=cofilin, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(free, 0 * U / T, source="Optional SSH2 pulse."),
    degradation(free, 0.05 / T, source="Assume SSH1-like 20 T lifetime when mobile."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
