"""P20020 RHEA:18105. Purified human PMCA1:NPTN, PMID 30190470,
ATP Km 519.5 µM. Map 1 U ATP to 1 mM locally as in l06_asna1.
The measured 325.5 nmol/min/mg cannot set turnover per U active
complex per T. Model active surface heterodimers only.

Compare SERCA store capture and external calcium recovery for the
same exchangeable pulse. Each exported calcium consumes one ATP.
Track the same bath and phosphate as PMCA3. No voltage prediction.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NeuroplastinPump(Component):
    source = (
        "Assume independent saturation and permissive calmodulin. Borrow "
        "PMCA3 calcium midpoint and match its rate at 1 U ATP by setting "
        "maximum turnover to 0.4 times 1.5195 per T. Buffer protons and water."
    )
    active: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    km = parameter(0.5195 * U, within=(0.001, 1000))
    half = parameter(0.5 * U, within=(0.001, 1000))
    turnover = parameter(0.6078 / T, nonnegative=True)
    export = cycle(rate=turnover * active * cyt / (half + cyt) * atp / (km + atp),
                   per_cycle=[move(1, cyt, bath), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)


active = cell.stock(cytosol, "surface_pmca1_nptn", U)
route = NeuroplastinPump(active=active, cyt=calcium, bath=bath, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional preassembled PMCA1:NPTN pulse."),
    degradation(active, 0.1 / T, source="Borrow PMCA3 illustrative 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
