"""Partition active VCP hexamers during PP1 biogenesis.

R03 CPX-8124 Description assigns SPI disassembly to VCP–UBXN2A.
P68543(0) leaves occupancy unresolved. EMBO J doi:10.15252/embj.2022113110
structures establish ubiquitin-independent remodeling with another
adaptor (p37). Borrow the separation of recruitment and disassembly,
without transferring p37 affinity or treating released PP1 as waste.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share,
    spend,
)
from runs.contributions import l09_vcp as v, l09_turnover as p
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Disassembly(Component):
    source = (
        "Assume exchange of UFD1/NPL4 for available UBXN2A upon SPI "
        "recruitment and restoration upon release. Only extraction-ready "
        "motors undergo existing basal loss. One occupied hexamer per SPI "
        "is illustrative. Use 1 T capture and processing times at unit "
        "reactants and the same pooled ATP budget as l09_vcp."
    )
    motor: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    engage = cycle(
        rate=recruitment * motor * intermediate,
        per_cycle=[spend(1, motor), spend(1, intermediate), form(1, engaged)],
    )
    # Count PP1 catalytic units, leaving SDS22 and inhibitor-3 outside
    # the balance. Recovered PP1 still needs a targeting partner.
    release = cycle(
        rate=activity * engaged * atp,
        per_cycle=[spend(1, engaged), spend(1, atp), form(1, motor),
                   form(1, released), form(1, adp)], publish_extent=True,
    )


intermediate = cell.stock(cytosol, "sds22_pp1_i3", U)
engaged = cell.stock(cytosol, "vcp_ubxn2a_spi", U)
released = cell.stock(cytosol, "released_pp1", U)
remodel = Disassembly(motor=v.motor, intermediate=intermediate, engaged=engaged,
                      released=released, atp=atp_c, adp=adp_c).named("pp1_disassembly")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (p.Access(pool=v.motor).named("vcp_motor_access"), remodel,
    SharedDraw(pool=released).named("cytosol_released_pp1_shared_draw"))
# With an SPI pulse, compare v.extraction.extract.extent at equal attached
# cargo. Motor plus engaged changes only by v.supply minus v.loss.
start: dict[Stock, Quantity] = {intermediate: 0 * U, engaged: 0 * U, released: 0 * U}
