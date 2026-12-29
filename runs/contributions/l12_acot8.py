"""Peroxisomal competition for a long-chain acyl-CoA pulse.

O14734 GO:0052816. PMID 11673457 reports broad chain specificity
and inhibition by free CoASH for recombinant mouse PTE-2. Borrow only
the direction of product feedback for human ACOT8. Assume the ACOX1
cohort comprises compatible straight-chain substrates. At equal input,
compare ACOX1 peroxide production with and without initial free CoASH.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_catalase import acyl, peroxisome
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThioesterHydrolysis(Component):
    source = (
        "Buffer water and protons. Assume unsaturated substrate, simple "
        "inhibitory occupancy at a separate site and a 1 U half-effect. "
        "Match uninhibited clearance to ACOX1 at 1 U enzyme and oxygen. "
        "Allow both reference rates at the common access ceiling."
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
coa = cell.stock(peroxisome, "coa", U)
reaction = ThioesterHydrolysis(enzyme=active, substrate=acyl, acid=acid, coa=coa)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Assume import balancing 1 U active enzyme."),
    degradation(active, 0.05 / T, source="Borrow 20 T lifetime from peroxisomal ACOX2."),
)
# Increments of free acid and CoASH match the input less residual acyl
# and cumulative ACOX1 extent. Count only CoASH released by this pulse.
start: dict[Stock, Quantity] = {active: 1 * U, acid: 0 * U, coa: 0 * U}
