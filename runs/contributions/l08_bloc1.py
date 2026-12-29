"""Optional pigment-cell allocation of a finite endosomal tubule cohort.

CPX-1910 Description and eight 1-copy participants (ECO:0000353).
Delevoye et al. Curr Biol 2016, PII S0960982215014141, implicate BLOC-1
with microtubules and actin in recycling tubule formation in melanocytic
cells. Direction to a lysosome-related organelle is one possible fate.
Competition with the WASH route is an assumption, not measured specificity.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.destinations import filament
from runs.contributions.l12_wash import attached
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TubuleAllocation(Component):
    source = (
        "Use bulk filament as in l12_wash, assuming motor availability and "
        "rapid BLOC-1 reuse. Treat attached tubules as common precursors. "
        "Only ordinary detached tubules provide the SNX30 carrier signal. "
        "Track membrane equivalents, without assigning ATG9A to pigment granules."
    )
    scaffold: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    directed: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    # At 1 U BLOC-1 match the WASH scission estimate per unit filament.
    capture = parameter(0.5 / (U * U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    allocation = share(precursor, capacity=ceiling * precursor, grant=proportional)
    divert = flow(
        source=precursor, target=directed, rate=capture * scaffold * polymer * precursor,
        publish_total=True,
    )
    arrive = flow(source=directed, target=delivered, rate=transit * directed)


bloc = cell.stock(cytosol, "pigment_route_bloc1", U)
directed = cell.stock(cytosol, "lro_directed_tubules", U)
delivered = cell.stock(cytosol, "lro_received_membrane", U)
allocation = TubuleAllocation(
    scaffold=bloc, polymer=filament, precursor=attached, directed=directed, delivered=delivered,
)
parts: tuple[Component, ...] = (allocation,)
# Begin without pigment-route commitment. Set bloc to 1 U for the optional
# short pulse, holding preassembled scaffold fixed. Attached + detached +
# directed + delivered then accounts for the full original tubule cohort.
start: dict[Stock, Quantity] = {bloc: 0 * U, directed: 0 * U, delivered: 0 * U}
