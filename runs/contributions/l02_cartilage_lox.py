"""R-HSA-2299620, PMID 7642541. Cartilage collagen XI forms
predominantly homotypic links. Follow only the smaller subset of
prealigned heterotypic II/XI sites. A supplied pair counts one
hydroxylated telopeptide and its available helical partner without
assigning which chain bears the aldehyde. Exclude the V/XI hybrid.

This pulse competes with type I hydroxylysine oxidation for BMP1-
activated extracellular LOX. Occupied sites hold one enzyme and one
copper each. Follow the initial divalent product only.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_hydroxyallysine import HydroxylysineCrosslink
from runs.contributions.l09_bmp1 import ammonia, oxidase, peroxide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrixLoxAccess(Component):
    source = (
        "Assume two free LOX pools per T, sufficient for the two "
        "unit tip pulses at the borrowed 1/(U T) capture rate."
    )
    enzyme: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)


tip, occupied, aldehyde, helix, linked = (
    cell.stock(cytosol, "matrix_ii_xi_" + name, U)
    for name in ("tip_hyl", "tip_lox", "tip_aldehyde", "helix_hyl", "divalent_link")
)
parts: tuple[Component, ...] = (
    MatrixLoxAccess(enzyme=oxidase),
    HydroxylysineCrosslink(
        enzyme=oxidase, tip=tip, occupied=occupied, aldehyde=aldehyde,
        ammonia=ammonia, peroxide=peroxide, helix=helix, linked=linked,
    ).named("cartilage_ii_xi"),
)
# Supply equal tip and helix cohorts only in the cartilage context.
start: dict[Stock, Quantity] = {s: 0 * U for s in (tip, occupied, aldehyde, helix, linked)}
