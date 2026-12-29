"""Reactome R-HSA-9033516. PTS2 post-import sites carry PEX7 and
Ub-PEX5L together on PEX2/10/12/13/14. Count these separately from
l08_pex5. PEX7 export depends on PEX5 export but they need not leave
together (mammalian import assays, PMID 24865970).

Recruitment temporarily takes one delivered PEX26, PEX1/6 unit and
ZFAND6 away from the free pools. The three limit parallel PEX5
extraction. After release USP9X recovers the long isoform separately.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_pex19 import delivered
from runs.contributions.l08_pex5 import available, motor, zfand6
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PtsTwoRecovery(Component):
    source = (
        "Lump preassembly and capture at low occupancy, one unit of each "
        "partner per site. Borrow 1 T at unit inputs and ATP lower bound "
        "from PEX5 extraction. Assume independent 2 T delay before PEX7 "
        "return. ZFAND6 conserved on this short pulse."
    )
    site: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    vacated: Stock = reads_amount(U)
    ub_pex5: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    extraction = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    dock = cycle(
        rate=capture * site * anchor * motor * adaptor,
        per_cycle=[move(1, site, engaged), spend(1, anchor), spend(1, motor), spend(1, adaptor)],
        publish_extent=True,
    )
    extract = cycle(
        rate=extraction * engaged * atp,
        per_cycle=[move(1, engaged, vacated), form(1, ub_pex5), form(1, pending),
                   form(1, anchor), form(1, motor), form(1, adaptor), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    recycle = flow(source=pending, target=free, rate=release * pending, publish_total=True)


long_conjugate = cell.stock(cytosol, "pts2_ub_pex5l", U)
site, engaged, pending, pex7 = (
    cell.stock(cytosol, name, U) for name in
    ("ub_pex5l_pex7_on_site", "pex7_extraction_complex", "pex7_awaiting_export", "pex7")
)
route = PtsTwoRecovery(site=site, anchor=delivered, motor=motor, adaptor=zfand6, engaged=engaged,
                       vacated=available, ub_pex5=long_conjugate, pending=pending, free=pex7,
                       atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
# Site pulse optional. Count PEX7 in site, engaged, pending and free.
# Assume one unit of free PEX7 for the ongoing ACAA1 supply.
start: dict[Stock, Quantity] = {
    long_conjugate: 0 * U, site: 0 * U, engaged: 0 * U, pending: 0 * U, pex7: 1 * U,
}
