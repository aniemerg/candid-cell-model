"""SLC16A6 O15403 RHEA:66328. PMID 35257743 HEK293T and
polarized Caco-2 cells support facilitated taurine efflux and
basolateral localization. Assume TauT samples the same extracellular
volume in this cohort. More MCT7 can increase taurine delivery to
TauT while displacing GABA. Each return spends two external Na
and one external chloride, in contrast to passive MCT7 passage.

Track taurine on both sides with FMO1 and PTER production. Keep
matrix taurine separate. Compare GABA receptor availability and
pump demand during equal cytosolic taurine loads.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l08_taut import taurine, tau_o
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TaurinePassage(Component):
    source = (
        "Assume dilute exchange, equal reference volumes and no ion "
        "coupling. Borrow the AQP3 neutral-solute permeability scale "
        "0.5/(U T) per active transporter."
    )
    active: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    permeability = parameter(0.5 / (U * T), nonnegative=True)
    export = flow(source=cyt, target=bath, rate=permeability * active * downhill.of(cyt, bath),
                  publish_total=True)
    entry = flow(source=bath, target=cyt, rate=permeability * active * downhill.of(bath, cyt),
                 publish_total=True)


active = cell.stock(cytosol, "basolateral_slc16a6", U)
route = TaurinePassage(active=active, cyt=taurine, bath=tau_o)
parts: tuple[Component, ...] = (
    route, Access(pool=tau_o).named("bath_taurine_access"),
    synthesis(active, 0 * U / T, source="Optional MCT7 delivery."),
    degradation(active, 0.1 / T, source="Borrow TauT 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
