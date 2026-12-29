"""UPB-Q96R06-Q9Y448. Build the astrin-SKAP complex from its two
subunits, so either supply limits plus-end tracking and kinetochore
stabilization.

PMID 21402792 (Dunsch et al. 2011, J Cell Biol; human mitotic cells):
kinastrin/SKAP (KNSTRN) is the major astrin (SPAG5) interacting
protein in mitotic cells and is required for astrin targeting to
microtubule plus ends proximal to EB1; cells depleted of kinastrin
mislocalize astrin and show the mitotic defects of astrin depletion.
This is direct binding within one complex, not shared membership in
a larger assembly: the paper names dynein light chain, Plk1 and Sgo2
as minor partners, which are not counted here.

l12_spag5 and l12_knstrn already treat the pair as one functional
astrin-SKAP complex with internal stoichiometry left implicit, and
that pool was supplied by hand. Coded here: one free astrin and one
free kinastrin make that complex, which EB1 plus-end tracking in
l12_knstrn, end-on kinetochore capture with PP1 delivery in
l12_spag5 and the NuMA route in l12_numa1_spag5 all draw on. So
either subunit's supply now limits all three, and the complex comes
apart into both.

One of each per complex is assumed, as those modules assume, and no
affinity or rate is in the paper, so the encounter and residence are
the borrowed l01_ska2 values. Not reproduced: the mislocalization
seen when kinastrin is overexpressed, which a one-to-one pairing
cannot show, since excess of either subunit here only drives complex
formation. That non-monotonic behaviour needs a mechanism the paper
does not resolve; unknown here, not absent. Both subunits start at
zero, so the default cell is unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_spag5 import free as complex_pool
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AstrinKinastrin(SkaPairing):
    source = (
        "PMID 21402792 kinastrin as the major astrin partner in "
        "mitotic cells. Assume one of each per functional complex, "
        "with the 1/(U T) encounter and 2 T residence of l01_ska2. "
        "No affinity reported."
    )


astrin = cell.stock(cytosol, "free_spag5", U)
kinastrin = cell.stock(cytosol, "free_knstrn", U)
parts: tuple[Component, ...] = (
    Access(pool=astrin).named("l02_free_astrin_access"),
    Access(pool=kinastrin).named("l02_free_kinastrin_access"),
    AstrinKinastrin(first=astrin, second=kinastrin,
                    pair=complex_pool).named("l02_astrin_kinastrin_pairing"),
    synthesis(astrin, 0 * U / T, source="Conditional mitotic astrin supply. Assumed."),
    synthesis(kinastrin, 0 * U / T, source="Conditional mitotic kinastrin supply. Assumed."),
    degradation(astrin, 0.05 / T, source="Assume a 20 T free lifetime over the mitotic pulse."),
    degradation(kinastrin, 0.05 / T, source="Assume the same 20 T free lifetime."),
)
# The complex counts one of each subunit; tip, docked and held states
# in the other modules each count one complex. Vary either subunit at
# matched EB1 and engaged KMN and compare tracking with capture.
start: dict[Stock, Quantity] = {astrin: 0 * U, kinastrin: 0 * U}
