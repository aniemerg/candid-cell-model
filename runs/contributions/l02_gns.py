"""Expose heparan termini for NAGLU and the lysosomal GlcNAc salvage route.

P15586, PMID 1463457. Track only terminal N-acetylglucosamine
6-sulfate. N-sulfated ends require distinct processing. Pool the
desulfated product with HGSNAT output. Essentials of Glycobiology,
NCBI Bookshelf NBK453095, supports sequential trimming and lysosomal
alpha-N-acetylglucosaminidase activity. Keep the shortened chains
separate until the next uronic acid and sulfation state are known.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_hexb import lumen
from runs.contributions.l09_sgsh import acetylated, sulfate
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HeparanTrimming(Component):
    source = (
        "P15586 reports 0.76 micromolar Km for a labeled GlcNAc6S-"
        "IdoA2S-anhydromannitol6S trisaccharide. Borrow for a similar "
        "nonreducing end at assumed 1 micromolar/U, not as a sulfate "
        "binding constant. Use 1/T GNS turnover and 1/T trimming at unit "
        "NAGLU, analogous to SGSH. Assume acidic lumen and excess water."
    )
    gns: Stock = reads_amount(U)
    naglu: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    half = parameter(0.76 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    expose = cycle(rate=turnover * gns * capped / (half + capped),
                   per_cycle=[move(1, capped, accessible), form(1, sulfate)], publish_extent=True)
    trim = cycle(rate=cleavage * naglu * accessible,
                 per_cycle=[move(1, accessible, remainder), form(1, sugar)], publish_extent=True)


gns = cell.stock(lysosome, "active_gns", U)
naglu = cell.stock(lysosome, "active_naglu", U)
capped = cell.stock(lysosome, "hs_terminal_glcnac6s", U)
remainder = cell.stock(lysosome, "naglu_trimmed_hs", U)
route = HeparanTrimming(gns=gns, naglu=naglu, capped=capped, accessible=acetylated,
                        sulfate=sulfate, remainder=remainder, sugar=lumen)
parts: tuple[Component, ...] = (
    route,
    *(part for enzyme in (gns, naglu) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume unit mature lysosomal cohort."),
        degradation(enzyme, 0.1 / T, source="Borrow SGSH 10 T mean lifetime."),
    )),
)
# Compare GlcNAc salvage at fixed Hex B load and variable GNS with
# a capped pulse. Capped + accessible + remainder changes only with
# HGSNAT input. Each increment in remainder releases one free GlcNAc.
start: dict[Stock, Quantity] = {gns: 1 * U, naglu: 1 * U, capped: 0 * U, remainder: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_gns = measured_lifetime("GNS", gns)
parts = life_gns.renew(parts)
start.update(life_gns.start)


life_naglu = measured_lifetime("NAGLU", naglu)
parts = life_naglu.renew(parts)
start.update(life_naglu.start)
