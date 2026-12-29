"""Compare calcium entry, calpain activation and P2X1 sodium flux
with equal external ATP and variable P2X6. Each closed or open receptor
retains two P2X2 and one P2X6. Open channels hold two ATP without cleavage.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l06_p2rx1 import atp
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MixedPurinergicChannel(Component):
    source = (
        "O15547 RHEA:29671. PMID 22378790 HEK293 responses and surface "
        "assembly support a 2:1 trimer. Assume two ATP suffice by analogy "
        "to P2X2 (PMID 22828800). Follow only calcium under an inward "
        "gradient. Assume stable subunit pulses and rapid surface delivery. "
        "Borrow P2X1 unit-input assembly and opening scales. Assume 1 T "
        "open lifetime, 0.1/T bath clearance at unit open channels and "
        "external ATP access capped at four pool equivalents per T."
    )
    two: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    assembly = parameter((1 / 3) / (U * U * T), nonnegative=True)
    gating = parameter(4 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(ligand, capacity=ceiling * ligand, grant=proportional)
    assemble = cycle(rate=assembly * two * two * six,
                     per_cycle=[spend(2, two), spend(1, six), form(1, closed)])
    activate = cycle(rate=gating * closed * ligand * ligand,
                     per_cycle=[spend(2, ligand), move(1, closed, opened)])
    close = cycle(rate=release * opened,
                  per_cycle=[form(2, ligand), move(1, opened, closed)])
    entry = flow(source=outside, target=inside, rate=permeability * opened * outside, publish_total=True)


two, six, closed, opened = (
    cell.stock(cytosol, name, U) for name in (
        "p2rx2_subunit", "p2rx6_subunit", "p2x2_6_closed", "p2x2_6_open",
    )
)
parts: tuple[Component, ...] = (
    MixedPurinergicChannel(two=two, six=six, closed=closed, opened=opened, ligand=atp,
                           outside=bath, inside=calcium),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (two, six, closed, opened)}
