"""A renal paracellular sodium path links two extracellular pools.

Use the shared pump bath as interstitium and a separate luminal pool.
At matched CLDN16 and a lower luminal Na concentration compare the
Na gradient available to SLC41A1 with and without CLDN19. Count sodium
across lumen, interstitium and cytosol. The junction never transfers Na
into cytosol. Do not infer direct Mg permeation or transepithelial voltage.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l10_nak import sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JunctionalSodium(Component):
    source = (
        "Q8N6F1. PMID 18188451 reports synergistic cation selectivity of "
        "CLDN16 and CLDN19 in pig kidney epithelia. Resolve only the "
        "joint sodium component. Assume opposing junction strands available, "
        "one effective pair per site, 1 T encounter at unit partners and "
        "2 T dwell. At fixed zero voltage assume equal effective volumes "
        "and 0.05/T passage at unit pairs, scaled to the Mg exchange pulse. "
        "Omit chloride conductance, single-claudin fluxes and other ions."
    )
    sixteen: Stock = reads_amount(U)
    nineteen: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    interstitium: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    permeability = parameter(0.05 / (U * T), nonnegative=True)
    bind = cycle(rate=association * sixteen * nineteen,
                 per_cycle=[spend(1, sixteen), spend(1, nineteen), form(1, paired)])
    unbind = cycle(rate=release * paired,
                   per_cycle=[spend(1, paired), form(1, sixteen), form(1, nineteen)])
    backflux = flow(source=interstitium, target=lumen,
                    rate=permeability * paired * interstitium, publish_total=True)
    return_flux = flow(source=lumen, target=interstitium,
                       rate=permeability * paired * lumen, publish_total=True)


sixteen = cell.stock(cytosol, "junctional_cldn16", U)
nineteen = cell.stock(cytosol, "junctional_cldn19", U)
paired = cell.stock(cytosol, "junctional_cldn16_cldn19", U)
lumen = cell.stock(cytosol, "renal_luminal_sodium", U)
route = JunctionalSodium(sixteen=sixteen, nineteen=nineteen, paired=paired,
                          lumen=lumen, interstitium=sodium_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {sixteen: 0 * U, nineteen: 0 * U, paired: 0 * U, lumen: 1 * U}
