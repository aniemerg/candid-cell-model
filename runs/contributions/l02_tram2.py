"""Q15035 PMID 14749390. TRAM2 associates with SERCA2b and collagen
in human cells. Model an optional stellate-cell route for the same
COL1A1 and COL1A2 messages as l04_tent5a. Use the noncardiac ER pool.
Physical association does not imply direct stimulation of SERCA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_tmem64 as pump
from runs.contributions.l04_tent5a import first, second
from runs.contributions.l06_secretory import site, free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LocalPump(Component):
    source = (
        "Assume one pump per TRAM2 position, excluding TMEM64 during "
        "residence. Match its free SERCA2b stoichiometry, turnover and "
        "Ca response in both idle and translocating states."
    )
    adapter: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    store: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * adapter * enzyme,
                 per_cycle=[move(1, adapter, local), spend(1, enzyme)])
    detach = cycle(rate=off * local, per_cycle=[move(1, local, adapter), form(1, enzyme)])
    _total = local + first + second
    _half = pump.transport.half
    uptake = cycle(rate=pump.transport.turnover * _total * atp * ca * ca / (_half * _half + ca * ca),
                   per_cycle=[move(2, ca, store), move(1, atp, adp), form(1, pi)], publish_extent=True)


class LocalCollagen(Component):
    source = (
        "Assume 1 T assembly at unit template, ribosome, SEC61 and "
        "local pair. Use ER Ca as a proxy for permissive folding, "
        "half delivery at 1 U stored and 1/T maximal transit. No "
        "stoichiometric consumption of lumenal Ca by collagen."
    )
    local: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    store: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    start_chain = cycle(rate=capture * local * message * ribosome * channel,
                        per_cycle=[move(1, local, busy), spend(1, ribosome), spend(1, channel)])
    finish = cycle(rate=delivery * busy * store / (1 * U + store),
                   per_cycle=[move(1, busy, local), form(1, ribosome), form(1, channel), form(1, chain)],
                   publish_extent=True)


adapter, local, a1, a2 = states = tuple(
    cell.stock(cytosol, "tram2_" + label, U) for label in (
        "available", "serca2b", "serca2b_sec61_col1a1", "serca2b_sec61_col1a2",
    )
)
parts: tuple[Component, ...] = (
    LocalPump(adapter=adapter, enzyme=pump.pump, local=local, first=a1, second=a2,
              ca=pump.calcium, store=pump.stored, atp=pump.atp_c, adp=pump.adp_c, pi=pump.phosphate_c),
    Access(pool=local).named("tram2_serca2b_access"),
    *(LocalCollagen(local=local, message=cohort[1], ribosome=free, channel=site, busy=busy,
                    chain=cohort[4], store=pump.stored).named(label)
      for cohort, busy, label in ((first, a1, "tram2_col1a1"), (second, a2, "tram2_col1a2"))),
)
# Compare chain sets and TMEM64 capture with fixed pump input.
# Both busy forms retain one pump, TRAM2, channel and ribosome.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
