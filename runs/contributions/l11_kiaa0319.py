"""KIAA0319 captures a late AP2 pit before dynamin scission.

Compare empty and occupied departures at fixed membrane and GTP.
Count captured as one KIAA0319 and one complete l11_aak1 neck.
The patch carries AP2 phosphate onward to GAPVD1. Internal cargo
counts from scission, without assuming immediate Rab5 fusion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_aak1 import neck, bud, amph, dynamin, membrane
from runs.contributions.l11_gapvd1 import coated
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DirectSelection(Component):
    source = (
        "Reactome R-HSA-8866277 PMID 19419997 mammalian cells, KIAA0319 "
        "binding AP2 mu2 and clathrin-dependent uptake. Assume accessible "
        "mu2 in an assembled neuronal neck and one surface cargo unit. "
        "Either alpha isoform permitted. Use existing assembled stock, "
        "no conversion from total hepatocyte copies. Borrow AMPH 1/T "
        "unit encounter, 2 T escape, 2/T access and lumped GTP cost."
    )
    surface: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    epsin: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    team: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    exits = share(captured, capacity=limit * captured, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    release = parameter(1 / (U * U * T), nonnegative=True)
    select = cycle(rate=binding * surface * pit,
                   per_cycle=[move(1, surface, captured), spend(1, pit)])
    abort = cycle(rate=escape * captured, per_cycle=[move(1, captured, surface), form(1, pit)])
    depart = cycle(rate=release * captured * membrane * donor,
                   per_cycle=[move(1, captured, internal), move(1, membrane, patch), form(1, epsin),
                              form(1, coat), form(1, adaptor), form(1, team), move(1, donor, released),
                              form(1, pi)], publish_extent=True)


class BudAccess(Component):
    source = "Share bud-ready membrane among unloaded and cargo-bearing departures at 2 pools/T."
    membrane: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    area = share(membrane, capacity=limit * membrane, grant=proportional)

 
surface, captured, internal = (
    cell.stock(cytosol, name, U) for name in ("surface_kiaa0319", "kiaa0319_ap2_neck", "internal_kiaa0319")
)
parts: tuple[Component, ...] = (
    BudAccess(membrane=bud),
    DirectSelection(surface=surface, pit=neck, captured=captured, internal=internal, membrane=bud,
                    patch=coated, epsin=membrane, coat=lattice, adaptor=amph, team=dynamin,
                    donor=gtp, released=gdp, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {surface: 0 * U, captured: 0 * U, internal: 0 * U}
