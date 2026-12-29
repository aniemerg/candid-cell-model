"""Q96T21 and PMID 35709277. Reserve one SECISBP2 per GPX1
message between entering the supported ribosome state and Sec
delivery. Assume a single translating ribosome per supplied template.
Include paused L30 complexes in both capacity reservations, treating
SBP2 as locally displaced but immediately available for rebinding on
that same RNA (PMID 23777426). A successful insertion frees SBP2,
while only completion frees the template. Use total capacities to
avoid another release reaction or a second count of ribosomes.

Compare 0.1 and 1 U cytosolic SECISBP2 at unit GPX1 template, matched
selenophosphate and GTP for free ribosomes and glutathione use. Include
waiting, held, docked, accepted and finishing in the ribosome balance. Supply capacities
inclusive of any existing loaded pulse. A supplied pulse in excess of
capacity can finish, but no further initiation until capacity is free.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l05_eefsec as sec, l06_rpl30 as pause
from runs.contributions.l04_u1 import vacant
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SecInitiation(Component):
    source = "Borrow Translation 1 T unit loading with one extra unit cofactor encounter."
    templates: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    accepted: Stock = reads_amount(U)
    finishing: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    _available = vacant.of(templates, waiting + held + docked + accepted + finishing)
    _competent = vacant.of(factor, waiting + held + docked + accepted)
    initiate = flow(source=free, target=waiting, rate=loading * free * _available * _competent,
                    publish_total=True)


templates = cell.stock(cytosol, "total_gpx1_templates", U)
factor = cell.stock(cytosol, "total_gpx1_secisbp2", U)
parts: tuple[Component, ...] = (
    SecInitiation(templates=templates, factor=factor, free=sec.free, waiting=sec.waiting,
                  held=pause.held, docked=sec.docked, accepted=sec.accepted, finishing=sec.engaged),
)
start: dict[Stock, Quantity] = {templates: 0 * U, factor: 0 * U}
