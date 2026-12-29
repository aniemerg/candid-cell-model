"""OmniPath Q9P253-Q9NZ52. PMID 16996030 human VPS18
monoubiquitinates GGA3 and the modified GAT domain loses
ubiquitin binding. Use the ubiquitin-positive endosomal pulse
of l11_vps25. Count occupied cargo in the VPS26B balance and
let released cargo return with its own tag still attached.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged, e2
from runs.contributions.l11_tbc1d3 import adaptor
from runs.contributions.l11_vps26b import eligible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GATOccupancy(Component):
    source = (
        "Use one prebound cargo ubiquitin as prerequisite, charged "
        "UBE2D as a replaceable donor and endosomal RING-active VPS18 "
        "as ligase without assigning an entire tether complex. Assume "
        "bound or modified endosomal GGA3 stays unavailable to TBC1D3 "
        "during this pulse. Borrow TBC1D3 unit-input encounter and "
        "2 T residence. Assume 1 T transfer at unit ligase and donor."
    )
    adaptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    recognize = cycle(rate=bind * adaptor * cargo,
                      per_cycle=[move(1, adaptor, held), spend(1, cargo)])
    escape = cycle(rate=release * held,
                   per_cycle=[move(1, held, adaptor), form(1, cargo)])
    transfer = cycle(rate=activity * held * enzyme * donor,
                     per_cycle=[move(1, held, modified), move(1, donor, idle), form(1, cargo)],
                     publish_extent=True)


enzyme = cell.stock(cytosol, "active_endosomal_vps18", U)
held = cell.stock(cytosol, "gga3_ub_cargo", U)
modified = cell.stock(cytosol, "endosomal_monoub_gga3", U)
parts: tuple[Component, ...] = (
    GATOccupancy(adaptor=adaptor, cargo=eligible, held=held, enzyme=enzyme, donor=charged,
                 idle=e2, modified=modified),
    Access(pool=adaptor).named("gga3_access"),
    Access(pool=held).named("gga3_cargo_access"),
    synthesis(enzyme, 0.05 * U / T, source="Assume balanced supply as for endosomal GEF."),
    degradation(enzyme, 0.1 / T, source="Borrow GEF lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {enzyme: 0.5 * U, held: 0 * U, modified: 0 * U}
