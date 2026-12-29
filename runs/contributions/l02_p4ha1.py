"""P13674 RHEA:18945. Separate type I ER hydroxylase from type II.

PMID 9211872, human recombinant enzymes. Use a P4HA1 homopair with
two P4HB subunits, no mixed alpha tetramer. Reported 2-oxoglutarate
Km 22 µM matches the P4HA2 value. Borrow its 1 U illustrative half
scale and turnover without assuming a measured equality of rates.
Catalysis delivers the same selected procollagen I cohort to P3H1 before FKBP10.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_p3h1 import early
from runs.contributions.l02_p4ha2 import TypeIIProlylHydroxylase, precursor
from runs.contributions.l03_bbox1 import gas, keto, succinate
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TypeIProlylHydroxylase(TypeIIProlylHydroxylase):
    source = (
        "P13674. Same ER cosubstrate exchange and active-site assumptions "
        "as P4HA2, applied to independently supplied type I tetramers."
    )


class CollagenProlineAccess(Component):
    source = "Allow two simultaneous reference hazards of 0.5/T."
    sites: Stock = reads_amount(U)
    limit = parameter(1 / T, nonnegative=True)
    access = share(sites, capacity=limit * sites, grant=proportional)


active = cell.stock(cytosol, "er_active_p4ha1_p4hb_tetramer", U)
parts: tuple[Component, ...] = (
    CollagenProlineAccess(sites=precursor),
    TypeIProlylHydroxylase(enzyme=active, proline=precursor, hydroxyproline=early,
                           donor=keto, oxygen=oxygen, succinate=succinate, gas=gas),
    synthesis(active, 0.05 * U / T, source="Match type II assembly at 1 U."),
    degradation(active, 0.05 / T, source="Borrow type II 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
