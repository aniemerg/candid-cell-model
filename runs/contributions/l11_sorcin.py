"""At equal Cav1.2 pulse and SR filling vary mobile sorcin and
compare SR release and TRIC-A activity. Each capped complex holds
one sorcin unit, four RyR2 subunits and one effective calcium.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cav12 import calcium, open_ryr, refractory
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SorcinClamp(Component):
    source = (
        "P30626 PMID 15709688 cardiac RyR inhibition and calcium-dependent "
        "membrane translocation (ED50 around 200 micromolar, local dyadic "
        "exposure). Do not infer a protease effect from PSEN2 binding. "
        "Treat shared calcium as a proxy with one effective ion per "
        "sorcin unit, midpoint 1 U without concentration mapping. Assume "
        "capture of open tetramer produces full inhibition and dissociation "
        "leaves a refractory channel. Match dyad 1/T inactivation at "
        "unit partners for binding and release. Stable pulse proteins."
    )
    soluble: Stock = reads_amount(U)
    ion: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=binding * soluble * ion, per_cycle=[move(1, soluble, local), spend(1, ion)])
    detach = cycle(rate=release * local, per_cycle=[move(1, local, soluble), form(1, ion)])
    block = cycle(rate=binding * local * opened,
                  per_cycle=[move(1, local, capped), spend(1, opened)], publish_extent=True)
    leave = cycle(rate=release * capped, per_cycle=[move(1, capped, local), form(1, spent)])


free, local, capped = states = tuple(cell.stock(cytosol, name, U) for name in (
    "soluble_sorcin", "sr_calcium_sorcin", "sr_calcium_sorcin_ryr2",
))
parts: tuple[Component, ...] = (
    SorcinClamp(soluble=free, ion=calcium, local=local, opened=open_ryr, capped=capped, spent=refractory),
    Access(pool=local).named("sorcin_access"),
    Access(pool=open_ryr).named("open_ryr2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
