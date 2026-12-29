"""Reactome R-HSA-9033505. A post-import pulse starts with a single
monoubiquitinated PEX5S or L occupying a PEX14/13/2/10/12 site.
Count sites, not individual membrane subunits. PEX19 delivery of PEX26
sets the anchor supply. R-HSA-9033533 recruits
ZFAND6, the PEX1/6 motor and PEX26 before extraction.

Cell-free PEX1/PEX6 extraction (PMID 36442669) followed by cytosolic
USP9X thioester cleavage (PMID 22371489) restores PEX5 and returns
ubiquitin to the pool accessible to UBA6. No new cargo loading here.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_pex19 import delivered
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReceptorRecovery(Component):
    source = (
        "Assume the same 1 T capture scale at unit inputs as the PEX7 "
        "branch. Cap each partner at twice its amount per T across both "
        "branches and free motor loss. Count one ATP equivalent per extraction "
        "as a lower bound, unknown motor step count. At unit occupancy "
        "and unit inputs use PEX19's 1 T transit scale for each step."
    )
    anchor: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    freed: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    dub: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    anchors = share(anchor, capacity=ceiling * anchor, grant=proportional)
    motors = share(motor, capacity=ceiling * motor, grant=proportional)
    adaptors = share(adaptor, capacity=ceiling * adaptor, grant=proportional)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    dock = cycle(
        rate=capture * occupied * motor * anchor * adaptor,
        per_cycle=[move(1, occupied, engaged), spend(1, motor), spend(1, anchor), spend(1, adaptor)],
        publish_extent=True,
    )
    extraction = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    extract = cycle(
        rate=extraction * engaged * atp,
        per_cycle=[move(1, engaged, freed), form(1, motor), form(1, anchor),
                   form(1, adaptor), form(1, conjugate), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    hydrolyze = cycle(rate=cleavage * dub * conjugate,
                      per_cycle=[move(1, conjugate, receptor), form(1, ub)], publish_extent=True)


# Cytosol index follows delivered PEX26 at the outer membrane face.
zfand6, engaged, motor, usp9x, occupied, available, conjugate, pex5 = (
    cell.stock(cytosol, name, U) for name in
    ("zfand6", "pex5_extraction_complex", "pex1_pex6_hexamer", "active_usp9x", "ub_pex5_on_import_site",
     "released_peroxisomal_import_site", "ub_pex5", "pex5")
)
route = ReceptorRecovery(anchor=delivered, motor=motor, adaptor=zfand6, engaged=engaged,
                          occupied=occupied, freed=available,
                         conjugate=conjugate, dub=usp9x, receptor=pex5, ub=ubiquitin,
                         atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    *(synthesis(e, 0.02 * U / T, source="Assume steady delivery of 1 U active units.")
      for e in (motor, usp9x)),
    *(degradation(e, 0.02 / T, source="Assume 50 T mean lifetime relative to a 1 T transit.")
      for e in (motor, usp9x)),
)
# Pulse occupied sites with PEX26 translation. Count PEX5 in occupied,
# engaged, conjugate and free. Count both engaged forms in the site balance.
# Assume one unit each of mobile PEX5 for ACOT4 and free docking sites for the ongoing ACAA1 supply.
start: dict[Stock, Quantity] = {
    zfand6: 1 * U, engaged: 0 * U, motor: 1 * U, usp9x: 1 * U, occupied: 0 * U, available: 1 * U, conjugate: 0 * U, pex5: 1 * U,
}
