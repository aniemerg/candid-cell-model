"""Follow a mixed ER pulse through the existing COPII route.

Supply 1 U each er1, er2 and available INSIG2. Vary the common
l02_insig2.retention.cholesterol from 0.03 to 0.07 at fixed INSIG1.
Read l11_insig1.golgi1 and golgi2. Available plus both INSIG2-held
pools conserves this cohort even as each cargo moves independently.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l02_insig2 as sites, l11_insig1 as cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SREBF1Retention(Component):
    source = (
        "CPX-25749 Description, inferred ECO:0005547. Use one effective "
        "site per SCAP cargo with unresolved (0) multiplicities. Borrow "
        "l02_insig2's cooperative response to buffered ER cholesterol "
        "(PMID 19041766 cultured cells, SREBP2 switch near 5 mol%). "
        "Assume equal sterol sensitivity and reference binding rates "
        "for SREBF1. Ignore oxysterols and new site synthesis."
    )
    mobile: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    capture = parameter(1.8 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    _level = sites.retention.cholesterol
    _mid = sites.retention.midpoint
    _fourth = _level * _level * _level * _level
    _response = _fourth / (_fourth + _mid * _mid * _mid * _mid)
    retain = cycle(
        rate=capture * mobile * available * _response,
        per_cycle=[spend(1, mobile), spend(1, available), form(1, retained)],
        publish_extent=True,
    )
    detach = cycle(
        rate=release * retained,
        per_cycle=[spend(1, retained), form(1, available), form(1, mobile)],
    )


held = cell.stock(cytosol, "insig2_srebf1_scap", U)
retention = SREBF1Retention(mobile=cargo.er1, available=sites.available, retained=held)
access = cargo.InsigAllocation(sites=sites.available).named("insig2_allocation")
parts: tuple[Component, ...] = (retention, access)
start: dict[Stock, Quantity] = {held: 0 * U}
