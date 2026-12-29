"""UBQLN2 occupancy of EPN1 slows concentration of arrestin cargo.

At equal ARRB2 compare selected receptors and neck occupancy for
AVPR2 and ADRB2. Each occupied UIM retains one partner of each kind.
Direct KIAA0319, EGFR and neuronal retrieval rates are unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class UIMBinding(Component):
    source = (
        "Reactome R-HSA-8866275 PMID 18199683 PLIC-2 binding to epsin. "
        "Select one effective UIM per EPN1, one UBQLN2 per site. Assume "
        "EPN3 encounter and 2 T residence, 2/T access. Hepatocyte EPN1 "
        "67700 copies/cell and half-lives 42.7/51.2 h (PMIDs 35579278, "
        "29449567) lack pit fraction and T calibration. Use model units."
    )
    free: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    sites = share(adaptor, capacity=limit * adaptor, grant=proportional)
    proteins = share(free, capacity=limit * free, grant=proportional)
    encounter = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=encounter * free * adaptor,
                 per_cycle=[move(1, free, bound), spend(1, adaptor)], publish_extent=True)
    unbind = cycle(rate=escape * bound, per_cycle=[move(1, bound, free), form(1, adaptor)])


class ArrestinSelection(Component):
    source = (
        "R-HSA-8866283 PMID 9169477 arrestin-clathrin contact. PMID "
        "18199683 PLIC-2 delays V2R and ADRB2 clustering after arrestin "
        "recruitment. Assume rapid access proportional to available UIM "
        "fraction including 0.25 U other adaptors. Borrow KIAA0319 "
        "one cargo per AP2 neck, 2/T access and AMPH/DNM1 kinetics."
    )
    epsin1: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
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
    _fraction = (0.25 * U + epsin1) / (0.25 * U + epsin1 + inhibited)
    select = cycle(rate=binding * surface * pit * _fraction,
                   per_cycle=[move(1, surface, captured), spend(1, pit)])
    abort = cycle(rate=escape * captured, per_cycle=[move(1, captured, surface), form(1, pit)])
    depart = cycle(rate=release * captured * membrane * donor,
                   per_cycle=[move(1, captured, internal), move(1, membrane, patch), form(1, epsin),
                              form(1, coat), form(1, adaptor), form(1, team), move(1, donor, released),
                              form(1, pi)], publish_extent=True)


epn1 = cell.stock(cytosol, "available_epn1", U)
free = cell.stock(cytosol, "available_ubqln2", U)
occupied = cell.stock(cytosol, "epn1_ubqln2", U)
parts: tuple[Component, ...] = (
    UIMBinding(free=free, adaptor=epn1, bound=occupied),
    synthesis(epn1, 0.05 * U / T, source="Assume balanced supply at 1 U free EPN1."),
    synthesis(free, 0 * U / T, source="Optional UBQLN2 pulse."),
    *(degradation(s, 0.05 / T, source="Borrow AAK1 free lifetime of 20 T.") for s in (epn1, free)),
)
start: dict[Stock, Quantity] = {epn1: 1 * U, free: 0 * U, occupied: 0 * U}
