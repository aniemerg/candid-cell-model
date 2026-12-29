"""P31040 RHEA:13713. PMC7519310 recombinant human SDHA
flavinylation supported by SDHAF2 and dicarboxylates. Choose a
rapidly equilibrating, nondepleting ligand approximation. FAD
remains bound after release. Only assembled complex II in l03_sdhb
uses the resulting flavin to reduce Q.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_sdhb import sdha, fumarate
from runs.contributions.l03_tmlhe import succinate
from runs.contributions.l03_slc25a32 import inside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Flavinylation(Component):
    source = (
        "Half-maximal flavinylation with 22 ± 2 micromolar succinate "
        "or 16 ± 2 micromolar fumarate. At local 100 micromolar/U "
        "assume additive occupancy weights. Use observed 0.15/min "
        "at 10 min/T as a reference 1.5/T bound-state scale. Assume "
        "1 U FAD midpoint and fast release after attachment."
    )
    apo: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    fad: Stock = reads_amount(U)
    succ: Stock = reads_amount(U)
    fum: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1.5 / T, nonnegative=True)
    associate = cycle(
        rate=binding * factor * apo,
        per_cycle=[spend(1, factor), spend(1, apo), form(1, bound)],
    )
    _weight = succ / (0.22 * U) + fum / (0.16 * U)
    load = cycle(
        rate=turnover * bound * fad / (1 * U + fad) * _weight / (1 + _weight),
        per_cycle=[spend(1, bound), spend(1, fad), form(1, holo), form(1, factor)],
        publish_extent=True,
    )


apo = cell.stock(matrix, "apo_sdha", U)
factor = cell.stock(matrix, "free_sdhaf2", U)
bound = cell.stock(matrix, "sdha_sdhaf2", U)
route = Flavinylation(apo=apo, factor=factor, bound=bound, fad=inside,
                      succ=succinate, fum=fumarate, holo=sdha)
# Closed assembly pulse. PMID 29449567 row 4251 hepatocyte SDHA
# half-lives 156.07 and 163.253 h cannot resolve free apo loss.
# Use only existing complex II retirement after assembly.
parts: tuple[Component, ...] = (route, Access(pool=inside).named("matrix_fad_access"))
# Replace initial flavinylated SDHA with apo at fixed SDHB input.
# Vary FAD delivery. One FAD is retained per new competent subunit.
start: dict[Stock, Quantity] = {apo: 0 * U, factor: 1 * U, bound: 0 * U}
