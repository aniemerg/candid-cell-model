"""Q96AC1 PMID 21325030. Podocyte work supports preferential PIP3
binding and lipid-sensitive integrin activation. Keep direct beta1
binding available. Test a local encounter advantage on lipid capture,
without requiring PIP3 for focal adhesion localization.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_tek import pip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kindlin import free, tail, bound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KindlinPresentation(Component):
    source = (
        "Assume one PIP3 per PH domain, unit binding and escape rates "
        "as for direct tail capture. Test twice that encounter rate "
        "at the membrane. Lump rapid lipid release on beta1 engagement."
    )
    helper: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    transfer = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=association * helper * lipid,
                 per_cycle=[move(1, helper, local), spend(1, lipid)])
    detach = cycle(rate=release * local, per_cycle=[move(1, local, helper), form(1, lipid)])
    join = cycle(rate=transfer * local * receptor,
                 per_cycle=[move(1, local, product), spend(1, receptor), form(1, lipid)],
                 publish_extent=True)


local = cell.stock(cytosol, "kindlin2_surface_pip3", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("free_kindlin2_access"),
    Access(pool=local).named("kindlin2_pip3_access"),
    KindlinPresentation(helper=free, lipid=pip3, local=local, receptor=tail, product=bound),
)
# Vary TEK input and compare migfilin recruitment and INPP5K access.
# Local holds one kindlin and one PIP3, no beta1 or actin.
start: dict[Stock, Quantity] = {local: 0 * U}
