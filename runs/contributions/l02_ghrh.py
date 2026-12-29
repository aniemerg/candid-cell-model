"""Optional pituitary receptor context, P01286 104869 (IDA), 104878 (IEA).

Human GHRH receptor structure doi:10.1038/s41467-020-18945-0 supports
ligand-bound recruitment of Gs. Reuse the l01_gipr occupancy equations
for one mature peptide per receptor with no internalization over the
pulse. Count the bound complex in both ligand and receptor totals.
Shared activated Gs drives existing ATP to cAMP conversion. There is
no additional ATP cost assigned to the nucleotide exchange itself.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_gipr import GIPROccupancy
from runs.contributions.l12_adrb2 import active, trimer
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GhrhRecruitment(GIPROccupancy):
    source = (
        "P01286, assume GIPR model parity for a short exposure, 1 T "
        "association at unit ligand, 2 T residence and 1/T Gs exchange "
        "at unit occupied receptor and GTP. No measured affinity implied."
    )


ligand = cell.stock(cytosol, "external_ghrh", U)
receptor = cell.stock(cytosol, "surface_ghrhr", U)
occupied = cell.stock(cytosol, "occupied_ghrhr", U)
response = GhrhRecruitment(ligand=ligand, receptor=receptor, occupied=occupied,
                           resting=trimer, signal=active, partner=partner, donor=gtp, released=gdp)
parts: tuple[Component, ...] = (response,)
# One illustrative receptor unit awaits an optional ligand and Gs pulse.
start: dict[Stock, Quantity] = {ligand: 0 * U, receptor: 1 * U, occupied: 0 * U}
