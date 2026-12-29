"""Reactome R-HSA-9033505. A post-import pulse starts with a single
monoubiquitinated PEX5S or L occupying a PEX14/13/2/10/12 site.
Count sites, not individual membrane subunits. PEX19 delivery of PEX26
sets the anchor supply. Assume ZFAND6 available at these sites.

Cell-free PEX1/PEX6 extraction (PMID 36442669) followed by cytosolic
USP9X thioester cleavage (PMID 22371489) restores PEX5 and returns
ubiquitin to the pool accessible to UBA6. No new cargo loading here.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_pex19 import delivered
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReceptorRecovery(Component):
    source = (
        "Assume rapid reversible recruitment of PEX1/6 to PEX26 with a "
        "1 U anchor midpoint. Count one ATP equivalent per extraction "
        "as a lower bound, unknown motor step count. At saturating anchor "
        "and unit inputs use PEX19's 1 T transit scale for each step."
    )
    anchor: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    freed: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    dub: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    extraction = parameter(1 / (U * U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    extract = cycle(
        rate=extraction * motor * occupied * atp * anchor / (anchor + 1 * U),
        per_cycle=[move(1, occupied, freed), form(1, conjugate), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    hydrolyze = cycle(rate=cleavage * dub * conjugate,
                      per_cycle=[move(1, conjugate, receptor), form(1, ub)], publish_extent=True)


# Cytosol index follows delivered PEX26 at the outer membrane face.
motor, usp9x, occupied, available, conjugate, pex5 = (
    cell.stock(cytosol, name, U) for name in
    ("pex1_pex6_hexamer", "active_usp9x", "ub_pex5_on_import_site",
     "released_peroxisomal_import_site", "ub_pex5", "pex5")
)
route = ReceptorRecovery(anchor=delivered, motor=motor, occupied=occupied, freed=available,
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
# conjugate and free. Occupied plus available conserves membrane sites.
start: dict[Stock, Quantity] = {
    motor: 1 * U, usp9x: 1 * U, occupied: 0 * U, available: 0 * U, conjugate: 0 * U, pex5: 0 * U,
}
