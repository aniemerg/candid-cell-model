"""A boundary cohort of human glutamate carboxypeptidase III.

R03 Q9Y3Q0 IEA 776333, GO:0004181. doi:10.1111/febs.13761 Fig 2A
reports human GCPIII catalytic efficiencies 1.80e5 and 2.16e5 M^-1 s^-1
for beta-citrylglutamate and NAAG respectively without added cations.
Borrow only their ratio under this condition. Metal dependence precludes
a universal preference. No conversion between assay and cellular units.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_gluk import glutamate
from runs.contributions.l09_folh1 import naa, peptide
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BoundaryHydrolysis(Component):
    source = (
        "PMID 27208881. Use the dilute limit with equal access to "
        "extracellular substrates, neglecting occupancy competition. "
        "Assume 1 T NAAG processing at 1 U active enzyme, matching the "
        "synthetic FOLH1 low-load scale. Bound cofactors and water implicit."
    )
    enzyme: Stock = reads_amount(U)
    bcg: Stock = reads_amount(U)
    naag: Stock = reads_amount(U)
    citrate: Stock = reads_amount(U)
    naa: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * T), nonnegative=True)
    relative = parameter(1.80 / 2.16, nonnegative=True)
    split_bcg = cycle(
        rate=relative * efficiency * enzyme * bcg,
        per_cycle=[spend(1, bcg), form(1, citrate), form(1, ligand)],
        publish_extent=True,
    )
    split_naag = cycle(
        rate=efficiency * enzyme * naag,
        per_cycle=[spend(1, naag), form(1, naa), form(1, ligand)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_naalad2", U)
bcg = cell.stock(cytosol, "beta_citrylglutamate_outside", U)
citrate = cell.stock(cytosol, "citrate_outside", U)
hydrolysis = BoundaryHydrolysis(enzyme=active, bcg=bcg, naag=peptide, citrate=citrate,
                               naa=naa, ligand=glutamate)
parts: tuple[Component, ...] = (
    hydrolysis, Access(pool=peptide).named("naag_access"),
    synthesis(active, 0 * U / T, source="Optional exposed enzyme cohort only."),
    degradation(active, 0.1 / T, source="Borrow illustrative 10 T FOLH1 surface lifetime."),
)
# The extracellular GluK pool receives glutamate, never cytosolic metabolism.
start: dict[Stock, Quantity] = {active: 0 * U, bcg: 0 * U, citrate: 0 * U}
