"""Can a pulse of acetylated alanine support AARS1 charging?

Compare hydrolysis on and off with 1 U supplied N-acetyl-L-alanine,
0.25 U free tRNA-Ala and no initial free alanine. Follow the shared
l06_aars1.charging.charge extent. LAT2 and ASCT1 can also use the
released alanine. Net acetate release equals hydrolysis minus condensation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l11_lat2 import alanine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlanineSalvage(Component):
    source = (
        "Q03154 rows 366852 (IDA, aminoacylase) and 366878 (TAS, cytosol). "
        "NCBI Gene 95 describes the active zinc-binding homodimer. "
        "Adapt Human-GEM 2.2.0 MAR04199 (CC BY 4.0), PMID 9518469: "
        "human enzyme hydrolyzes acetylalanine. Reverse direction follows "
        "the model, without inferring a physiological flux. Assume buffered "
        "water, rapid product removal from the active site and low "
        "occupancy. At 0.25 U active dimer assume fractional hydrolysis "
        "0.5/T, comparable to the illustrative LAT2 exchange timescale. "
        "Assume reverse flux 1 percent of forward at unit substrate and "
        "unit products to represent a hydrolytic bias. No measured Keq."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    alanine: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    reverse = parameter(0.02 / (U * U * T), nonnegative=True)
    condense = cycle(
        rate=reverse * enzyme * acetate * alanine,
        per_cycle=[spend(1, acetate), spend(1, alanine), form(1, substrate)],
        publish_extent=True,
    )
    hydrolyze = cycle(
        rate=activity * enzyme * substrate,
        per_cycle=[spend(1, substrate), form(1, alanine), form(1, acetate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_acy1_dimer", U)
acetylalanine = cell.stock(cytosol, "n_acetyl_l_alanine", U)
acetate = cell.stock(cytosol, "acetate", U)
salvage = AlanineSalvage(enzyme=active, substrate=acetylalanine, alanine=alanine, acetate=acetate)
supply = synthesis(active, 0.025 * U / T, source="Assume steady dimer assembly at 0.25 U.")
loss = degradation(active, 0.1 / T, source="Borrow the synthetic 10 T enzyme lifetime of DTD1.")
parts: tuple[Component, ...] = (salvage, supply, loss)
# Pulse absent at baseline, no prior acetate credited.
start: dict[Stock, Quantity] = {active: 0.25 * U, acetylalanine: 0 * U, acetate: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_acy1 = measured_lifetime("ACY1", active)
parts = life_acy1.renew(parts)
start.update(life_acy1.start)
