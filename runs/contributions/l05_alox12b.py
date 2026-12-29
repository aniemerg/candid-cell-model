"""Follow linoleate still esterified to epidermal omega-hydroxyceramide.

R03 O75342 66569 supports barrier context by similarity. Prefer the
substrate-specific 9R product from PMID 21558561 over inferred 9S
annotation 66549. Borrow sequential chemistry from enzyme and mammalian
skin studies, selecting only the ALOXE3 epoxyalcohol branch. Omit keto
branching, hydrolysis and envelope coupling. Cytosol labels membrane
access and supplies the same finite oxygen as MAOA.

Supply accessible ester in an epidermal state. Compare ALOX12B action
with zero activity at matched ALOXE3. Follow oxygen left for MAOA reset.
Ester count is constant and one O2 enters each newly oxidized ester,
including after rearrangement. No free peroxide release.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EpidermalOxidation(Component):
    source = (
        "Assume accessible substrate and iron-loaded enzymes. Match "
        "both initial hazards at 0.5/T for unit catalyst and oxygen "
        "to resolve the intermediate over a several-T pulse."
    )
    oxidase: Stock = reads_amount(U)
    isomerase: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxidation = parameter(0.5 / (U * U * T), nonnegative=True)
    rearrangement = parameter(0.5 / (U * T), nonnegative=True)
    insert = cycle(rate=oxidation * oxidase * ester * gas,
                   per_cycle=[move(1, ester, intermediate), spend(1, gas)], publish_extent=True)
    rearrange = flow(source=intermediate, target=product,
                     rate=rearrangement * isomerase * intermediate, publish_total=True)


alox12b = cell.stock(cytosol, "active_alox12b", U)
aloxe3 = cell.stock(cytosol, "active_aloxe3", U)
ester = cell.stock(cytosol, "linoleoyl_omega_hydroxyceramide", U)
oxidized = cell.stock(cytosol, "ceramide_9r_hydroperoxy_ester", U)
rearranged = cell.stock(cytosol, "ceramide_epoxyalcohol_ester", U)
processing = EpidermalOxidation(oxidase=alox12b, isomerase=aloxe3, gas=oxygen,
                                ester=ester, intermediate=oxidized, product=rearranged)
parts: tuple[Component, ...] = (processing, *(
    part for enzyme in (alox12b, aloxe3) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume 1 U steady active capacity for a supplied pulse."),
        degradation(enzyme, 0.05 / T, source="Assume mean lifetime ten times a 2 T substrate step."),
    )
))
start: dict[Stock, Quantity] = {
    alox12b: 1 * U, aloxe3: 1 * U, ester: 0 * U, oxidized: 0 * U, rearranged: 0 * U,
}
