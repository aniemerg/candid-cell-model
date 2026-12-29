"""Illustrative endosomal sorting limit on existing cargo return.

R03 CPX-2211 Description and Complex properties (ECO:0005547) link CCC
and Retriever to recycling. McNally et al., doi:10.1038/ncb3610 Fig. 4,
found cytosolic redistribution of Retriever and missorting of alpha5beta1
integrin in FAM21-null HeLa cells. Borrow the localization dependence only.
Treat the synthetic MYO6 cohort as sorting dependent, without identifying
it as integrin or claiming a measured MYO6-to-RAB11B itinerary.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions import l01_wash as wash, l11_cargo as cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Commander(Component):
    source = (
        "CPX-1168 WASHC2C complex as a proxy for accessible FAM21 scaffold "
        "in both VCA states. Assume reversible recruitment of intact Commander "
        "to endosomes without consuming scaffold. Pool membrane-associated "
        "complexes with cytosol by location convention. No synthesis or loss "
        "during this short redistribution experiment."
    )
    closed: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    cargo_inside: Stock = reads_amount(U)
    # Assumed 0.5 U scaffold gives equal recruitment and release hazards,
    # so half of the 0.5 U cohort localizes at equilibrium. At 0.25 U
    # localized, sorting permits 0.25/T versus RAB11B demand of 0.4/T.
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    sorting = parameter(1 / (U * T), nonnegative=True)
    recruit = flow(source=mobile, target=localized, rate=binding * (closed + exposed) * mobile)
    detach = flow(source=localized, target=mobile, rate=release * localized)
    # One existing return route. Its grant is the lesser of sorting and delivery.
    limit = share(cargo_inside, capacity=sorting * localized * cargo_inside, grant=proportional)


mobile = cell.stock(cytosol, "mobile_commander", U)
localized = cell.stock(cytosol, "endosomal_commander", U)
commander = Commander(
    closed=wash.closed, exposed=wash.exposed, mobile=mobile, localized=localized,
    cargo_inside=cargo.internalized,
)
parts: tuple[Component, ...] = (commander,)
start: dict[Stock, Quantity] = {mobile: 0.5 * U, localized: 0 * U}
