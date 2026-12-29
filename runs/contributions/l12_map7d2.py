"""Optional neuronal track context for the shared kinesin-1 stock.

R03 Q96T17 GO:0008017, GO:0019894. PMID 30784582: proximal axonal
MAP7D2 promotes kinesin-1 cargo entry in neurons. Represent accessible
MAP7D2 already on the lattice, bundling unresolved loading and activation
into recruitment. Motor turnover and access remain owned by l01_syne4.
Leave its optional envelope nodes absent for the neuronal comparison.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_syne4 import mobile
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AxonalRecruitment(Component):
    source = (
        "Assume one reusable motor slot per decorated track equivalent. "
        "Borrow l01_syne4 model rates for capture, release and ATP use "
        "at fixed load. One ATP becomes ADP per cycle, phosphate implicit. "
        "Cycling reports energetic demand without inferring cargo counts."
    )
    available: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * available * motor,
                 per_cycle=[spend(1, available), spend(1, motor), form(1, active)])
    unload = cycle(rate=release * active,
                   per_cycle=[spend(1, active), form(1, available), form(1, motor)])
    step = flow(source=atp, target=adp, rate=turnover * active * atp, publish_total=True)


sites = cell.stock(cytosol, "map7d2_decorated_sites", U)
engaged = cell.stock(cytosol, "map7d2_recruited_kinesin1", U)
recruitment = AxonalRecruitment(available=sites, motor=mobile, active=engaged, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (recruitment,)
# Add 1 U sites to expose the neuronal route. Sites + engaged is conserved.
start: dict[Stock, Quantity] = {sites: 0 * U, engaged: 0 * U}
