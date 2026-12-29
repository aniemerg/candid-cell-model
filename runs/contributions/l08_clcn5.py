"""P51795 RHEA:29567. PMID 15752747, transferrin-positive
early/recycling endosomes in mouse proximal tubule cultures.
Extrapolate chloride accumulation to a human NHE6/9-accessible
fraction. Assume a preacidified pulse under permissive voltage.
Pump feedback on electrical driving force remains outside this
approximation. No pH inferred from proton stock.

Compare endosomal sodium uptake and surface pump demand with equal
initial proton reserve. For each two chlorides accumulated, return
one proton to cytosol. Include NHE6 and NHE9 in both proton totals.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l09_clcn7 import ChlorideAccumulation
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l11_nhe6 import protons
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EarlyChlorideExchange(ChlorideAccumulation):
    source = (
        "Count competent protomer sites in assembled ClC-5. Borrow "
        "ClC-6 and ClC-7 acid-driven 0.25/(U T) coefficient and two "
        "1 U chloride occupancy scales. No OSTM1 requirement."
    )


active = cell.stock(cytosol, "recycling_endosome_clcn5_sites", U)
chloride = cell.stock(cytosol, "recycling_endosome_chloride", U)
route = EarlyChlorideExchange(carrier=active, cyt=chloride_in, lumen=chloride,
                              proton=protons, returned=h_in)
parts: tuple[Component, ...] = (
    route,
    # NEDD4L tagging in l09_clcn5_nedd4l draws on the same sites as the loss here.
    Access(pool=active).named("l08_clcn5_sites_access"),
    synthesis(active, 0 * U / T, source="Optional renal pulse. Hepatocyte total copies lack site mapping."),
    degradation(active, 0.1 / T, source="Borrow NHE6 mean residence of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, chloride: 0 * U}
