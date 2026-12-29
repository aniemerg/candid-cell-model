"""O15084. PMID 35512830 Figs 4 and 7 support a trimeric PP6
complex and a link to MOB1 Thr35 phosphorylation. Model effective
dephosphorylation as a hypothesis, without inferring direct substrate
recognition from the cellular association. No migration output.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_rab40c import client
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AnkyrinTargeting(Component):
    source = (
        "Supply catalytic PPP6C already paired with one SAPS subunit. "
        "Recruit one shared ANKRD28. Assume complex dissociation before "
        "RAB40C targeting and protection of bound core. Choose 1 T "
        "unit encounter and 2 T residence. Assume one T35 mark removed "
        "per T per trimer at unit substrate. No other MOB1 marks tracked."
    )
    core: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=association * core * regulator,
                     per_cycle=[move(1, core, active), spend(1, regulator)])
    split = cycle(rate=release * active, per_cycle=[move(1, active, core), form(1, regulator)])
    reset = cycle(rate=activity * active * marked,
                  per_cycle=[move(1, marked, plain), form(1, pi)], publish_extent=True)


core, active, marked, plain = (
    cell.stock(cytosol, name, U) for name in (
        "ppp6c_saps", "ppp6c_saps_ankrd28", "mob1_pt35", "mob1_unmarked_t35",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=client).named("ankrd28_access"),
    Access(pool=core).named("pp6_core_access"),
    AnkyrinTargeting(core=core, regulator=client, active=active, marked=marked,
                     plain=plain, pi=phosphate_c),
    synthesis(core, 0 * U / T, source="Optional assembled core pulse."),
    degradation(core, 0.1 / T, source="Borrow adjacent RAB40C free lifetime."),
)
# At matched ANKRD28 compare ubiquitin demand and MOB1 reset. Include
# each trimer in the ANKRD28 and PP6 core balances. MOB1 is conserved.
start: dict[Stock, Quantity] = {s: 0 * U for s in (core, active, marked, plain)}
