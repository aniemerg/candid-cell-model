"""O43592. Resolve a tRNA-first branch alongside concerted loading.
At low RanGTP compare free XPOT for METTL1 and TRMT61A cargo with
and without prebinding. Each intermediate carries one eligible RNA
and one receptor, but no Ran until commitment. Only the existing
ternary state crosses, with Ran hydrolysis and return in l05_xpot.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_xpot as x
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class XpotPrebinding(Component):
    source = (
        "PMID 9512417 and 9660920, cooperative exportin-t complex. "
        "Kutay et al. estimate about 0.6 micromolar tRNA Kd without "
        "RanGTP. Assume 0.1 micromolar/U locally, off rate 1/T and "
        "on rate 1/6 per U per T. Use 1 T commitment at unit RanGTP, "
        "neglecting subsequent RNA escape before pore transit."
    )
    receptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    binding = parameter((1 / 6) / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=binding * receptor * cargo,
                 per_cycle=[move(1, cargo, partial), spend(1, receptor)])
    release = cycle(rate=off * partial, per_cycle=[move(1, partial, cargo), form(1, receptor)])
    commit = cycle(rate=recruitment * ran * partial,
                   per_cycle=[move(1, partial, loaded), spend(1, ran)], publish_extent=True)


partial = cell.stock(nucleus, "xpot_trna_before_ran", U)
parts: tuple[Component, ...] = (
    Access(pool=x.extended).named("xpot_eligible_access"),
    XpotPrebinding(receptor=x.receptor, cargo=x.extended, partial=partial,
                   ran=x.ran_gtp, loaded=x.bound),
)
start: dict[Stock, Quantity] = {partial: 0 * U}
