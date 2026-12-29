"""At fixed bradykinin pulse vary XPNPEP2 and follow B2 capture
and CAT1 substrate. Each initial clipping event leaves an octapeptide
and one bath Arg. Keep the two positional products separate, omitting
subsequent digestion during the first-pass comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_cat1 import bath
from runs.contributions.l10_cpm import ligand
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AminoClipping(Component):
    source = (
        "O43895 PMID 15361070, soluble recombinant human membrane APP. "
        "Use apparent bradykinin Km 75 uM at assumed 100 uM/U surface "
        "scale, excluding the 837 uM tripeptide assay. Assume transfer "
        "to anchored holoenzyme, buffered water and CPM turnover scale."
    )
    enzyme: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    shortened: Stock = reads_amount(U)
    arg: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.75 * U, within=(0.001, 1000))
    trim = cycle(
        rate=turnover * enzyme * intact / (half + intact),
        per_cycle=[move(1, intact, shortened), form(1, arg)], publish_extent=True,
    )


active = cell.stock(cytosol, "surface_gpi_xpnpep2", U)
product = cell.stock(cytosol, "surface_des_arg1_bradykinin", U)
parts: tuple[Component, ...] = (
    AminoClipping(enzyme=active, intact=ligand, shortened=product, arg=bath),
    synthesis(active, 0 * U / T, source="Optional delivery of mature surface enzyme."),
    degradation(active, 0.1 / T, source="Borrow 10 T CPM lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, product: 0 * U}
