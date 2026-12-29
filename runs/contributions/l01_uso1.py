"""PMIDs 10903204 and 14736916. Activated Rab1 recruits p115
to early secretory membranes. Treat the membrane Rab1B cohort as
accessible during tethering. Compare GBF1 docking and BET1-dependent
post-COPII cargo arrival across p115 inputs. Both basal and assisted
routes draw the same BET1 and STX5:GOSR2. Retained Rab carries GTP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_bet1 import free, partners, q
from runs.contributions.l11_gbf1 import rab
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TetherRecruitment(Component):
    source = (
        "Assume one p115 dimer per accessible Rab1B, dissociating before "
        "GTP hydrolysis. Represent SNARE facilitation as an increment "
        "to Q-set assembly equal to basal at 1 U bound tether. Borrow "
        "BET1 1 T binding at unit input and 4 T residence. Retain the "
        "preexisting SEC22B pairing and cargo transit rules."
    )
    tether: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    bet: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    assist = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=capture * tether * active, per_cycle=[move(1, tether, bound), spend(1, active)])
    leave = cycle(rate=off * bound, per_cycle=[move(1, bound, tether), form(1, active)])
    prime = cycle(rate=assist * bound * bet * pair,
                  per_cycle=[move(1, bet, scaffold), spend(1, pair)], publish_extent=True)


tether = cell.stock(cytosol, "free_uso1_dimer", U)
bound = cell.stock(cytosol, "rab1b_gtp_uso1", U)
parts: tuple[Component, ...] = (
    TetherRecruitment(tether=tether, active=rab, bound=bound, bet=free, pair=partners, scaffold=q),
    Access(pool=tether).named("uso1_dimer_access"),
    Access(pool=free).named("uso1_bet1_access"),
    Access(pool=partners).named("uso1_stx5_gosr2_access"),
    synthesis(tether, 0 * U / T, source="Optional assembled p115 supply."),
    degradation(tether, 0.05 / T, source="Assume 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {tether: 0 * U, bound: 0 * U}
