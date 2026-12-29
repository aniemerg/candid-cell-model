"""P40126 RHEA:13041, PMID 18435614. Low-thiol melanosomal
branch. Lump cyclization and redox exchange of two dopaquinones into
dopachrome plus DOPA for TYR. Match unit TYR scale with 1/T quinone
depletion at 1 U and 1/T tautomerization at unit mature DCT.
Approximate slower spontaneous rearrangement as 0.1/T DHI plus CO2,
omitting minor spontaneous DHICA. Allow fast CO2 exchange. Compare
CO2 delivery to the shared gas pool at matched oxygen and TYR.
Each DHI retains eight carbons and DHICA retains nine."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow, move, proportional, share
from runs.contributions.l06_tyr import melanosome, dopa, product
from runs.contributions.l03_bbox1 import gas


class MelanosomalTautomerase(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    chrome: Stock = reads_amount(U)
    dhica: Stock = reads_amount(U)
    dhi: Stock = reads_amount(U)
    quinone: Stock = reads_amount(U)
    dopa: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    exchange = parameter(0.5 / (U * T), nonnegative=True)
    conversion = parameter(1 / (U * T), nonnegative=True)
    spontaneous = parameter(0.1 / T, nonnegative=True)
    capacity = parameter(2 / T, nonnegative=True)
    access = share(chrome, capacity=capacity * chrome, grant=proportional)
    recycle = cycle(rate=exchange * quinone * quinone,
                    per_cycle=[spend(2, quinone), form(1, chrome), form(1, dopa)],
                    publish_extent=True)
    retain = flow(source=chrome, target=dhica, rate=conversion * active * chrome,
                  publish_total=True)
    release = cycle(rate=spontaneous * chrome,
                    per_cycle=[move(1, chrome, dhi), form(1, gas)], publish_extent=True)


active = cell.stock(melanosome, "active_dct", U)
chrome = cell.stock(melanosome, "l_dopachrome", U)
dhica = cell.stock(melanosome, "dhica", U)
dhi = cell.stock(melanosome, "dhi", U)
reaction = MelanosomalTautomerase(
    active=active,
    chrome=chrome,
    dhica=dhica,
    dhi=dhi,
    quinone=product,
    dopa=dopa,
    gas=gas,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    chrome: 0 * U,
    dhica: 0 * U,
    dhi: 0 * U,
}
