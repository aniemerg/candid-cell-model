"""MAR20037 RHEA:59905. For a finite interfacial C8 aldehyde pulse
compare LDH and GSR redox input. Each C8 acid reduces one cofactor,
then can enter the matrix for ACSM4 or ACSF2. No CoA transfer across
the membrane. Assume negligible simultaneous C16 loading.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_aldh3b1 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_acsm4 import octanoate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OctanalOxidation(Component):
    source = (
        "P43353 PMC3457645 human recombinant apparent Km octanal 8 µM "
        "with NAD+, NAD+ 316 µM, NADP+ 1041 µM. At 100 µM/U assume "
        "same aldehyde midpoint with either cofactor, independent "
        "aldehyde binding, competitive cofactor occupancy and equal "
        "1/T maximum. Buffer water and H+. PMC8082564 mouse liver "
        "free octanoate use motivates optional net hepatic delivery "
        "with rapid matrix trapping. Assume 1/T when selected."
    )
    sites: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    n: Stock = reads_amount(U)
    nh: Stock = reads_amount(U)
    p: Stock = reads_amount(U)
    ph: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transport = parameter(0 / T, nonnegative=True)
    _n = n / (3.16 * U)
    _p = p / (10.41 * U)
    _rate = turnover * sites * aldehyde / (0.08 * U + aldehyde) / (1 + _n + _p)
    use_nad = cycle(rate=_rate * _n, per_cycle=[move(1, aldehyde, acid), move(1, n, nh)],
                    publish_extent=True)
    use_nadp = cycle(rate=_rate * _p, per_cycle=[move(1, aldehyde, acid), move(1, p, ph)],
                     publish_extent=True)
    deliver = flow(source=acid, target=imported, rate=transport * acid, publish_total=True)


substrate = cell.stock(cytosol, "octanal", U)
acid = cell.stock(cytosol, "octanoate", U)
route = OctanalOxidation(sites=active, aldehyde=substrate, acid=acid, imported=octanoate,
                         n=nad, nh=nadh, p=nadp, ph=nadph)
parts: tuple[Component, ...] = (route, Access(pool=substrate).named("octanal_access"))
start: dict[Stock, Quantity] = {substrate: 0 * U, acid: 0 * U}
