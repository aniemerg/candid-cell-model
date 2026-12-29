"""One NUDT18 pool draws on prenyl donors and returns cytosolic Pi.

Q6ZVK8 rows 500685 and 500687, RHEA:48128. Scaletti et al.,
doi:10.1111/febs.17202 Table 1, recombinant NUDT18 in vitro:
FPP and GGPP Km 18.8 and 17.9 micromolar, kcat 0.52 and 0.15/s.
Use a hypothetical local scale of 10 micromolar per substrate U.
Keep the turnover ratio, setting reference FPP turnover to 1/T
for comparison with GGPS1. Assume one competing site, buffered Mg
and water. Other substrates and isoprenol formation omitted.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_dolichol import fpp
from runs.contributions.l05_ggtase import ggpp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PrenylHydrolysis(Component):
    source = (
        "GO:0106405. Count one phosphate release per hydrolysis. Treat "
        "prenyl monophosphates as retained products unavailable to prenylation."
    )
    enzyme: Stock = reads_amount(U)
    fpp: Stock = reads_amount(U)
    ggpp: Stock = reads_amount(U)
    fp: Stock = reads_amount(U)
    ggp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    kf = parameter(1.88 * U)
    kg = parameter(1.79 * U)
    turnover = parameter(1 / T, nonnegative=True)
    ratio = parameter(0.15 / 0.52, nonnegative=True)
    _available = turnover * enzyme / (1 + fpp / kf + ggpp / kg)
    short = cycle(rate=_available * fpp / kf,
                  per_cycle=[spend(1, fpp), form(1, fp), form(1, pi)], publish_extent=True)
    long = cycle(rate=ratio * _available * ggpp / kg,
                 per_cycle=[spend(1, ggpp), form(1, ggp), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_nudt18", U)
fp = cell.stock(cytosol, "farnesyl_phosphate", U)
ggp = cell.stock(cytosol, "geranylgeranyl_phosphate", U)
reaction = PrenylHydrolysis(enzyme=active, fpp=fpp, ggpp=ggpp, fp=fp, ggp=ggp, pi=phosphate_c)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced NUDT18 supply at 1 U.")
loss = degradation(active, 0.05 / T, source="Assume a 20 T active lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# Compare zero turnover at matched IPP and FPP. Both products count
# Pi delivered to competing GAPDH and mitochondrial import routes.
start: dict[Stock, Quantity] = {active: 1 * U, fp: 0 * U, ggp: 0 * U}
