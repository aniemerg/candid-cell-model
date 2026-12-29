"""Compare ALOX15 supply at matched linoleate release by CES1.

Count one chain diverted from acyl activation per oxygenation, retained
as 13(S)-HpODE or 13(S)-HODE. Each reduction supplies one GSSG to GSR.
Without completed GPX1, hydroperoxide persists in this limited route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_linoleate_cpt import acid
from runs.contributions.l05_eefsec import gpx1
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_gsr import gssg
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FreeLinoleate(Component):
    source = (
        "Human-GEM 2.2.0 MAR02440 (CC BY 4.0), RHEA:22781. Select "
        "ALOX15 P16050, assuming iron loaded, dilute 0.5/T oxygenation "
        "at unit enzyme and O2 as in l05_alox12b. PMC9827380 recombinant "
        "human GPX1 free fatty hydroperoxides vs H2O2 motivate 0.15 of "
        "l05_eefsec reduction coefficient, illustrative class ratio. "
        "One GSH encounter limits reduction, two spent. Buffer water."
    )
    enzyme: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    insertion = parameter(0.5 / (U * U * T), nonnegative=True)
    removal = parameter(0.15 / (U * U * T), nonnegative=True)
    oxidize = cycle(rate=insertion * enzyme * gas * substrate,
                    per_cycle=[move(1, substrate, peroxide), spend(1, gas)], publish_extent=True)
    reduce = cycle(rate=removal * reductase * peroxide * reduced,
                   per_cycle=[move(1, peroxide, alcohol), spend(2, reduced), form(1, oxidized)],
                   publish_extent=True)


active = cell.stock(cytosol, "active_alox15", U)
hpode = cell.stock(cytosol, "13s_hpode", U)
hode = cell.stock(cytosol, "13s_hode", U)
parts: tuple[Component, ...] = (
    FreeLinoleate(enzyme=active, gas=oxygen, substrate=acid, peroxide=hpode, alcohol=hode,
                  reductase=gpx1, reduced=gsh, oxidized=gssg),
    synthesis(active, 0.05 * U / T, source="Assume unit expressing cohort at balance."),
    degradation(active, 0.05 / T, source="Assume 20 T iron-loaded lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, hpode: 0 * U, hode: 0 * U}
