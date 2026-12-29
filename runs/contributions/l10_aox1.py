"""At fixed SIRT1 release and NNMT, compare a mature hepatic AOX1
cohort to no AOX1. Follow residual methylated product and cytosolic
peroxide clearance. Count methylated plus both pyridone equivalents
against NNMT extent. Leave product export outside the comparison.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_catalase import cytosolic
from runs.contributions.l06_nnmt import methylated
from runs.contributions.l09_phospho2 import pyridoxal
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MethylNicotinamideOxidation(Component):
    source = (
        "Downstream of MAR07676. Human liver cytosol PMID 22453079 "
        "supports both 2- and 4-pyridones, pooled without inferring "
        "a ratio. Human AOX1 PMID 37247262. Count cofactor-loaded "
        "sites and assume two-electron oxygen reduction or rapid "
        "dismutation, buffered water and protons. Assume 1 U half "
        "scales and slow 0.1/T turnover for the persistent NNMT pool."
    )
    sites: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    # MAR08102 Q06278 RHEA:23725. One pyridoxal released by
    # PHOSPHO2 or PDXP enters 4-pyridoxate instead of PLP.
    # Count this endpoint in the B6 balance. Assume identical
    # 1 U midpoint and turnover until relative kinetics are known.
    _shared = turnover * sites * oxidant / (oxidant + 1 * U) / (1 * U + substrate + vitamin)
    vitamin_loss = cycle(
        rate=_shared * vitamin,
        per_cycle=[move(1, vitamin, acid), spend(1, oxidant), form(1, peroxide)], publish_extent=True,
    )
    oxidize = cycle(
        rate=_shared * substrate,
        per_cycle=[move(1, substrate, product), spend(1, oxidant), form(1, peroxide)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_aox1_sites", U)
pyridoxate = cell.stock(cytosol, "4_pyridoxate", U)
pyridones = cell.stock(cytosol, "methyl_pyridone_carboxamides", U)
route = MethylNicotinamideOxidation(
    vitamin=pyridoxal, acid=pyridoxate,
    sites=active, substrate=methylated, product=pyridones, oxidant=oxygen, peroxide=cytosolic,
)
parts: tuple[Component, ...] = (
    Access(pool=pyridoxal).named("pyridoxal_access"),
    route, degradation(active, 0.05 / T, source="Finite adult liver pulse, assumed 20 T site lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, pyridones: 0 * U, pyridoxate: 0 * U}
