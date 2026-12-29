"""A short extracellular ATP pulse and a distinct intracellular ATP cost.

Supply 1 U subunits and 1 U ATP outside. Compare faster desensitization
and follow sodium entry and l10_nak pump turnover. Each channel state
counts three subunits. External ATP remains bound in open and desensitized
states. The pump draws from cytosolic ATP. Only inward Na is resolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class P2X1Pulse(Component):
    source = (
        "P51575 rows 295793 and 295797 (IDA). Human cryo-EM structures "
        "doi:10.1038/s41467-024-52636-4 motivate trimeric closed and "
        "ATP-bound desensitized states. Approximate opening by concerted "
        "occupancy of three sites. No recovery or hydrolysis during the "
        "pulse. Lump surface delivery into assembly. Assume 1/T initial "
        "subunit consumption at unit input, faster activation followed by "
        "rapid desensitization. Borrow l06_gluk sodium entry scale."
    )
    subunit: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    assembly = parameter((1 / 3) / (U * U * T), nonnegative=True)
    gating = parameter(4 / (U * U * U * T), nonnegative=True)
    closure = parameter(2 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    assemble = cycle(rate=assembly * subunit * subunit * subunit,
                     per_cycle=[spend(3, subunit), form(1, closed)])
    activate = cycle(
        rate=gating * atp * atp * atp * closed,
        per_cycle=[spend(3, atp), spend(1, closed), form(1, opened)],
        publish_extent=True,
    )
    desensitize = flow(source=opened, target=inactive, rate=closure * opened)
    entry = flow(source=outside, target=inside, rate=permeability * opened * outside, publish_total=True)


atp = cell.stock(cytosol, "atp_outside", U)
subunit = cell.stock(cytosol, "p2rx1_subunit", U)
closed = cell.stock(cytosol, "p2x1_closed", U)
opened = cell.stock(cytosol, "p2x1_open", U)
inactive = cell.stock(cytosol, "p2x1_desensitized", U)
pulse = P2X1Pulse(
    subunit=subunit, closed=closed, opened=opened, inactive=inactive, atp=atp,
    outside=sodium_out, inside=sodium_in,
)
# P2X1 here and P2RY2 in l10b_p2ry2_atp both spend this released
# nucleotide, so the pool is split here, in its owner's file.
parts: tuple[Component, ...] = (pulse, Access(pool=atp).named("outside_atp_access"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (atp, subunit, closed, opened, inactive)}
