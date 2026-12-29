"""Human-GEM MAR07190. Keep intact thioesters on the cytosolic ER face.

At fixed GPAT4 and cytosolic palmitoyl-CoA compare LPA production and
CPT1 access during an oleate pulse. Include both loaded forms in the
FABP1 balance. Count each bound C16 with its own CoA through delivery,
until GPAT4 releases CoA. Surface deposition remains reversible.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_fatp4 import OleateDelivery, apo
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_palmitoyl_lpa import PalmitoylEntry, enzyme, acyl_c, glycerol3p, lpa, coa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ThioesterDelivery(OleateDelivery):
    source = (
        "PMID 8136369 recombinant rat L-FABP, oleoyl and fluorescent "
        "acyl-CoA binding, two sites with high affinity Kd 3-14 µM. "
        "Extrapolate to human palmitoyl-CoA. Borrow oleate on-rate "
        "1/(U T) and off-rates 0.25 and 0.5/T, giving first-site "
        "Kd 5 µM at illustrative 20 µM/U. No mixed ligand states."
    )


one = cell.stock(cytosol, "fabp1_one_palmitoyl_coa", U)
two = cell.stock(cytosol, "fabp1_two_palmitoyl_coa", U)
local = cell.stock(cytosol, "er_surface_palmitoyl_coa", U)
parts: tuple[Component, ...] = (
    ThioesterDelivery(free=acyl_c, local=local, empty=apo, one=one, two=two),
    # Same GPAT4 in its dilute regime. Both local and bulk fluxes
    # use the same glycerol backbone and make the same sn-1 product.
    PalmitoylEntry(active=enzyme, donor=local, acceptor=glycerol3p,
                   product=lpa, released=coa).named("gpat4_local_palmitoyl_transfer"),
    Access(pool=local).named("er_surface_palmitoyl_coa_access"),
    Access(pool=one).named("fabp1_one_thioester_access"),
    Access(pool=two).named("fabp1_two_thioesters_access"),
)
start: dict[Stock, Quantity] = {one: 0 * U, two: 0 * U, local: 0 * U}
