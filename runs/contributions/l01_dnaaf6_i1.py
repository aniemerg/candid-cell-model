"""PMID 28176794 Fig 6, respiratory cilia tomography implicates
PIH1D3 in I1/f assembly. Test a cytosolic HSP90-dependent maturation
step for both heavy chains. The direct clients and order are unknown.
Supply immature chains in place of their l12_dnah2 ready inputs.
Vary DNAI2 at fixed DNAAF6 and follow I1 light-chain incorporation.
Each occupied cohort retains one helper, one HSP90 dimer and one
chain. Each completed transfer returns both helpers and one ADP + Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_dnaaf6 import helper
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_dnah2 import dnah2, dnah10
from runs.contributions.l12_fkbp8 import empty
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IOneMaturation(Component):
    source = (
        "Assume committed encounter with a PIH1D3-containing complex "
        "and permissive remaining chaperones. Borrow the UNC45A "
        "motor-folding 1 T unit encounter and 1 T completion at unit "
        "ATP. One effective HSP90 hydrolysis per chain, buffered water."
    )
    factor: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * factor * chaperone * client,
                 per_cycle=[move(1, client, occupied), spend(1, factor), spend(1, chaperone)])
    mature = cycle(rate=turnover * occupied * atp,
                   per_cycle=[move(1, occupied, ready), form(1, factor), form(1, chaperone),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


two, ten, first, second = states = tuple(cell.stock(cytosol, name, U) for name in (
    "immature_dnah2", "immature_dnah10", "dnaaf6_hsp90_dnah2", "dnaaf6_hsp90_dnah10",
))
parts: tuple[Component, ...] = tuple(
    IOneMaturation(factor=helper, chaperone=empty, client=chain, occupied=occupied, ready=ready,
                   atp=atp_c, adp=adp_c, pi=phosphate_c).named(name)
    for chain, occupied, ready, name in ((two, first, dnah2, "prepare_dnah2"), (ten, second, dnah10, "prepare_dnah10"))
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
