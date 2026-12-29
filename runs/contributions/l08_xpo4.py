"""Q9C0E2, PMID 10944119. The ternary structure (PMID 27306458)
supports one hypusinated eIF5A, XPO4 and Ran-GTP per assembly.

Supply a nuclear cohort in place of an equal portion of cytosolic
active eIF5A for redistribution. Count both loaded complexes with the
free forms. Delivered factor supports late proline-demand elongation.
XPOT competes for nuclear Ran-GTP. No new eIF5A maturation included.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l05_xpot as x
from runs.contributions.l08_ranbp1 import bp, pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_eif5a import active
from runs.contributions.l08_nup98 import resident, primed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class RanCargoExport(Component):
    source = (
        "Borrow XPOT unit-input recruitment and 1 T transit at reference "
        "pore abundance. Q9C0E2 (PMIDs 10944119, 16449645) supports "
        "RANBP1-driven disassembly. Assume rapid receptor return and "
        "1 T stripping at 1 U RANBP1. Hand the resulting Ran-GTP pair "
        "to soluble RanGAP1 in l08_ranbp1 for hydrolysis."
    )
    cargo: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    bp: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    stripping = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * cargo * receptor * ran,
                 per_cycle=[move(1, cargo, loaded), spend(1, receptor), spend(1, ran)])
    cross = flow(source=loaded, target=arrived, rate=transit * loaded * (pore + primed),
                 publish_total=True)
    release = cycle(rate=stripping * bp * arrived,
                    per_cycle=[move(1, arrived, delivered), form(1, receptor),
                               move(1, bp, pair)], publish_extent=True)


cargo = cell.stock(nucleus, "nuclear_hypusinated_eif5a", U)
receptor = cell.stock(nucleus, "xpo4", U)
loaded = cell.stock(nucleus, "xpo4_ran_gtp_eif5a", U)
arrived = cell.stock(cytosol, "arrived_xpo4_ran_gtp_eif5a", U)
route = RanCargoExport(cargo=cargo, receptor=receptor, ran=x.ran_gtp, loaded=loaded,
                                pore=resident, primed=primed, arrived=arrived, bp=bp, pair=pair,
                                delivered=active)
parts: tuple[Component, ...] = (route, Access(pool=bp).named("soluble_ranbp1_access"))
# Fixed receptor cohort over a short pulse, comparable to the 1 U Ran supply.
start: dict[Stock, Quantity] = {cargo: 0 * U, receptor: 1 * U, loaded: 0 * U, arrived: 0 * U}
