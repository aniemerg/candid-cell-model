"""O75800. Does cytosolic heavy-chain handoff limit outer-arm supply?

PMC6044906 supports a ZMYND10:FKBP8:HSP90 dynein maturation relay.
Follow one compatible DNAH5 precursor through an occupied DNAAF11
relay in a motile-cilia context. Select this order before the
l01_dnaaf1 readiness step as a hypothesis. No specific direct
ZMYND10:DNAH5 contact or complete arm assembly inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_dnaaf1 import pending
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_dnaaf11 import paired, relay
from runs.contributions.l12_hsp90 import waiting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DyneinClientRelay(Component):
    source = (
        "Assume one DNAAF11 per ZMYND10 and one heavy chain per "
        "relay. Match unit association of l12_dnaaf11 and single "
        "effective ATP hydrolysis of l12_hsp90. Retain ADP until "
        "its existing exchange step. Closed factor pulse."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    relay: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    encounter = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=assembly * first * second, per_cycle=[move(1, first, pair), spend(1, second)])
    capture = cycle(rate=encounter * relay * client,
                    per_cycle=[move(1, client, held), spend(1, relay)])
    handoff = cycle(rate=turnover * held * atp,
                    per_cycle=[move(1, held, released), form(1, pair), form(1, waiting),
                               move(1, atp, pi)], publish_extent=True)


first, second, client, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_dnaaf11", "free_zmynd10", "dnah5_before_relay", "dnah5_zmynd10_relay",
))
parts: tuple[Component, ...] = (
    DyneinClientRelay(first=first, second=second, pair=paired, relay=relay, client=client,
                      held=held, released=pending, waiting=waiting, atp=atp_c, pi=phosphate_c),
)
# Replace preassembled factors and pending clients by individual
# inputs. Compare distal and proximal arm supply across ZMYND10.
# Held retains one pair, one DNAH5, two HSP90AA1 and two FKBP8.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
