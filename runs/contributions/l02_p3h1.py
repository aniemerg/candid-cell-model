"""Q32P28 RHEA:22872. ER P3H1 isoform 1 in the human CRTAP/PPIB
complex (PMID 39245686). Follow one exposed alpha1(I) proline per
procollagen equivalent. The remaining P4HA site is on another proline.
The ordering of these two selected opportunities is an assumption.
Both processed and bypass chains enter the same P4HA1/2 precursor.
Count the 3-hydroxylation extent before pooling, without assigning a
folding penalty, obligatory modification or extracellular activity.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_p4ha2 import precursor
from runs.contributions.l03_bbox1 import gas, keto, succinate
from runs.contributions.l08_p3h2 import ProcollagenSite
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TypeOne3Hydroxylation(ProcollagenSite):
    source = (
        "Borrow ER P3H2 effective exchange, iron and ascorbate assumptions "
        "and 0.5/T hazards at unit inputs. Count active ternary units "
        "independent of higher-order association. Keep PPIB isomerase "
        "activity implicit in the onward processing delay."
    )


active = cell.stock(cytosol, "er_p3h1_crtap_ppib", U)
early = cell.stock(cytosol, "procollagen_i_p3h1_accessible", U)
modified = cell.stock(cytosol, "procollagen_i_3hydroxyproline", U)
parts: tuple[Component, ...] = (
    TypeOne3Hydroxylation(enzyme=active, nascent=early, modified=modified, mature=precursor,
                          donor=keto, oxygen=oxygen, acid=succinate, gas=gas),
    synthesis(active, 0.05 * U / T, source="Assume complex assembly at unit abundance."),
    degradation(active, 0.05 / T, source="Borrow P3H2 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, early: 0 * U, modified: 0 * U}
