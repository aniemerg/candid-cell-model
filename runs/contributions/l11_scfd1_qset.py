"""At fixed USO1-Rab1B and BET1 input vary available SCFD1.
Compare Golgi arrival and COG4-dependent retrograde assembly. Each
primed contact includes one USO1 dimer, one GTP-Rab1B, one SCFD1
and one BET1-STX5-GOSR2 set. Complete adds SEC22B and releases
the facilitators back into their original pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_uso1 import bound
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_bet1 import q, sec22b, complete
from runs.contributions.l11_cog4 import sly
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TetheredPair(Component):
    source = (
        "R-HSA-5694446 PMID 25406594 p115 release on SNARE assembly, "
        "PMID 11035026 mammalian Q complex and SEC22B. Assume one "
        "SCFD1 recruited through STX5, with tether and SM departing "
        "on completion. Alternative to spontaneous pairing. Use USO1 "
        "unit encounter and 4 T dwell, BET1 unit completion. Existing "
        "SCFD1 supply and loss remain in l11_cog4. Hepatocyte 127000 "
        "BET1 copies/cell (PMID 35579278 row 2200), 74.545/75.946 h "
        "half-lives (PMID 29449567 row 5634) lack available fraction "
        "and time mapping. Keep the pulse conserved."
    )
    tether: Stock = reads_amount(U)
    sm: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    vesicular: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.25 / T, nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(rate=capture * tether * sm * target,
                  per_cycle=[move(1, target, held), spend(1, sm), spend(1, tether)])
    leave = cycle(rate=escape * held,
                  per_cycle=[move(1, held, target), form(1, sm), form(1, tether)])
    join = cycle(rate=pairing * held * vesicular,
                 per_cycle=[move(1, held, complete), spend(1, vesicular), form(1, sm), form(1, tether)],
                 publish_extent=True)


held = cell.stock(cytosol, "rab1b_uso1_scfd1_early_q_set", U)
parts: tuple[Component, ...] = (
    TetheredPair(tether=bound, sm=sly, target=q, held=held, vesicular=sec22b, complete=complete),
    Access(pool=bound).named("rab1b_uso1_access"),
    Access(pool=held).named("scfd1_qset_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
