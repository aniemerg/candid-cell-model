"""At fixed exposed 16:0/18:1 phosphatidate vary LIPH and follow
LPAR6 occupancy, PLPP2 drainage and FABP1 loading. One substrate
releases one palmitate, retaining the oleoyl chain and phosphate
on LPA. Keep PLPP2's dioleoyl substrate distinct.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_fabp1 import bath
from runs.contributions.l09_lpar6 import lpa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OuterLipase(Component):
    source = (
        "Q8WWY8 RHEA:40943 PMID 12963729, R-HSA-6792445. "
        "PMID 19386608 supports 2-acyl LPA recognition. Assume immediate "
        "surface access, negligible acyl migration over a short pulse, "
        "buffered water and protons. Borrow PLPP2 illustrative turnover "
        "and 1 U PA midpoint for this separate exposed lipid cohort."
    )
    enzyme: Stock = reads_amount(U)
    pa: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    cleave = cycle(rate=turnover * enzyme * pa / (half + pa),
                   per_cycle=[move(1, pa, ligand), form(1, acid)], publish_extent=True)


active = cell.stock(cytosol, "surface_liph", U)
pa = cell.stock(cytosol, "outside_palmitoyl_oleoyl_pa", U)
parts: tuple[Component, ...] = (
    OuterLipase(enzyme=active, pa=pa, ligand=lpa, acid=bath),
    synthesis(active, 0 * U / T, source="Optional surface-associated LIPH pulse."),
    degradation(active, 0.05 / T, source="Borrow PLPP2 surface residence of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, pa: 0 * U}
