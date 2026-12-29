"""Q9C0D2. doi:10.1038/ncomms12567 reports human daughter centriole
conversion and direct CEP295-dependent recruitment of CEP192. Use
this conversion to supply the next round of parent opportunities.
Assume completion permits subsequent CEP63 recruitment, without
asserting a direct interaction between CEP192 and CEP63.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ccdc14 import vacant
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProximalWall(TransContact):
    source = (
        "One CEP295 set per prior-cycle CEP135-positive wall. Borrow "
        "the l01_cep135 contact scale of 1 T at 1 U and 2 T residence."
    )


class ParentConversion(Component):
    source = (
        "Assume one matched CEP192 set per occupied wall with other "
        "maturation steps permissive. Match l12_ccdc14 encounter at "
        "1 T per unit partner. Retain both sets through parent use."
    )
    primed: Stock = reads_amount(U)
    pcm: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    convert = cycle(rate=loading * primed * pcm,
                    per_cycle=[move(1, primed, ready), spend(1, pcm)], publish_extent=True)


wall, scaffold, primed, pcm = states = tuple(cell.stock(cytosol, name, U) for name in (
    "prior_cycle_unconverted_wall", "cep295_sets", "prior_wall_cep295", "cep192_sets",
))
parts: tuple[Component, ...] = (
    ProximalWall(receptor=wall, sites=scaffold, occupied=primed),
    Access(pool=primed).named("cep295_wall_access"),
    ParentConversion(primed=primed, pcm=pcm, ready=vacant),
)
# Replace direct vacant input with prior walls. Compare parental
# CEP152 capture across CEP295 inputs. Sum wall, primed and cumulative
# conversions for prior walls, excluding current nascent daughters.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
