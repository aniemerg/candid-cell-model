"""Competition between G-actin and PP1 for PHACTR1.

Q9C0D0, PMID 22976292 supports reciprocal actin and PP1 access.
PMID 32975518 reports substrate recognition and decreased IRSp53
S455 phosphorylation in NIH3T3 cells. Transfer one effective tracer
site to a human PPP1CA comparison. Vary actin monomer at fixed
regulator and compare IRSp53 reset, GADD34 assembly and filament
growth. Include the actin complex once in ACTB and PHACTR1 totals
and active holoenzyme in both protein totals. Each site releases
one Pi. No new substrate phosphorylation during the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ActinSwitch(Component):
    source = (
        "Track a single competitive RPEL site, leaving other actin "
        "contacts unresolved. Assume 1 T unit encounters and 2 T "
        "residence for either partner. Use dilute 1/T reset at 1 U "
        "active complex, permissive metal and buffered water."
    )
    regulator: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    sequester = cycle(rate=bind * regulator * monomer,
                      per_cycle=[move(1, regulator, held), spend(1, monomer)])
    release = cycle(rate=off * held, per_cycle=[move(1, held, regulator), form(1, monomer)])
    recruit = cycle(rate=bind * regulator * catalytic,
                    per_cycle=[move(1, regulator, active), spend(1, catalytic)])
    leave = cycle(rate=off * active, per_cycle=[move(1, active, regulator), form(1, catalytic)])
    reset = cycle(rate=transfer * active * marked,
                  per_cycle=[move(1, marked, plain), form(1, pi)], publish_extent=True)


regulator, held, active, marked, plain = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("phactr1", "phactr1_actb", "phactr1_ppp1ca", "irsp53_ps455", "irsp53_s455")
)
parts: tuple[Component, ...] = (
    ActinSwitch(regulator=regulator, monomer=actb_protein, held=held, catalytic=ppp1ca,
                active=active, marked=marked, plain=plain, pi=phosphate_c),
    Access(pool=regulator).named("phactr1_access"),
    synthesis(regulator, 0 * U / T, source="Optional regulator supply."),
    degradation(regulator, 0.05 / T, source="Borrow free PPP1CA 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
