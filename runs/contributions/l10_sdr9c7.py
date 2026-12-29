"""Q8NEX9 RHEA:82471. PMID 31671075 recombinant SDR9C7 and mouse
epidermal lipid measurements support NAD-dependent conversion of
the trans-9,10-epoxy-11E-13-alcohol to its 13-ketone. Use only
the accessible ALOXE3 product of the epidermal pulse. Include the
ketone in the acylceramide total. One additional NADH, no further
oxygen use or release of free fatty acid. Stop before protein coupling.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l05_alox12b import rearranged
from runs.contributions.l06_ldh4 import nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcylceramideOxidation(Component):
    source = (
        "Assume membrane access and substrate-limited forward flux "
        "with buffered protons. Match ALOXE3 0.5/T substrate loss "
        "at unit enzyme and NAD. No direct rate measurement used."
    )
    enzyme: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * enzyme * alcohol * oxidized,
        per_cycle=[move(1, alcohol, ketone), move(1, oxidized, reduced)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_epidermal_sdr9c7", U)
ketone = cell.stock(cytosol, "ceramide_epoxyketone_ester", U)
reaction = AcylceramideOxidation(enzyme=active, alcohol=rearranged, ketone=ketone,
                                 oxidized=nad, reduced=nadh)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, ketone: 0 * U}
