"""Peroxisomal competition for a long-chain acyl-CoA pulse.

O14734 GO:0052816. PMID 11673457 reports broad chain specificity
and inhibition by free CoASH for recombinant mouse PTE-2. Borrow only
the direction of product feedback for human ACOT8. Assume the ACOX1
cohort comprises compatible straight-chain substrates. At equal input,
compare ACOX1 peroxide production with and without initial free CoASH.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_catalase import acyl, peroxisome
from runs.contributions.l08_acot4 import coa
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThioesterHydrolysis(Component):
    source = (
        "Buffer water and protons. Assume unsaturated substrate, simple "
        "inhibitory occupancy at a separate site and a 1 U half-effect. "
        "Match uninhibited clearance to ACOX1 at 1 U enzyme and oxygen. "
        "Read feedback from the shared peroxisomal CoASH pool in l08_acot4."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=activity * enzyme * substrate * half / (half + coa),
        per_cycle=[spend(1, substrate), form(1, acid), form(1, coa)],
        publish_extent=True,
    )


active = cell.stock(peroxisome, "active_acot8", U)
acid = cell.stock(peroxisome, "long_chain_fatty_acid", U)
reaction = ThioesterHydrolysis(enzyme=active, substrate=acyl, acid=acid, coa=coa)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Assume import balancing 1 U active enzyme."),
    degradation(active, 0.05 / T, source="Borrow 20 T lifetime from peroxisomal ACOX2."),
)
# Each hydrolysis adds one acid and one CoASH. Use the hydrolysis
# extent for this contribution because other routes exchange CoASH.
start: dict[Stock, Quantity] = {active: 1 * U, acid: 0 * U}
