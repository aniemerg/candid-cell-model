"""Compare TNAP metalation with and without a Golgi ZIP13 cohort.

Supply ZnT5/6 with luminal protons. Count one Zn per accessible unit,
two per metalated TNAP and include zinc lost with retired sites.
Keep ZIP13 off when considering a distinct vesicular localization.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l08_zinc import mobile
from runs.contributions.l11_znt5 import lumen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GolgiZincReturn(Component):
    source = (
        "Q96H72 RHEA:29351. PMID 21917916 supports human Golgi "
        "homodimers. PMID 23213233 reports vesicular localization "
        "outside ER/Golgi and supports cytosolic zinc delivery. Select "
        "the first context only. Assume net release with no obligatory "
        "counterion, borrowing ZnT5 0.25 U midpoint and 0.5/T maximum "
        "for matched transport capacity. Share with TNAP above two "
        "lumenal pools/T. No claim about iron transport."
    )
    carrier: Stock = reads_amount(U)
    luminal: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(luminal, capacity=limit * luminal, grant=proportional)
    half = parameter(0.25 * U, within=(0.001, 1000))
    turnover = parameter(0.5 / T, nonnegative=True)
    release = flow(source=luminal, target=cyt, rate=turnover * carrier * luminal / (half + luminal),
                   publish_total=True)


active = cell.stock(cytosol, "golgi_zip13_dimers", U)
route = GolgiZincReturn(carrier=active, luminal=lumen, cyt=mobile)
supply = synthesis(active, 0 * U / T, source="Optional Golgi-localized homodimer pulse.")
loss = degradation(active, 0.1 / T, source="Borrow ZnT5/6 illustrative 10 T residence.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
