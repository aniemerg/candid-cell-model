"""P16435 RHEA:24040. Select hepatic ER CYP8B1 (NCBI CDD cd20633)
converting 7-alpha-hydroxycholest-4-en-3-one to the 7-alpha,12-alpha
diol on the cholic acid branch. One POR NADPH oxidation supplies two
successive single electrons to one productive P450 cycle. Count only
POR outside preassigned complexes such as l05_lss CYP51A1:POR.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l11_hsd3b7 import product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SterolHydroxylation(Component):
    source = (
        "Assume rapid POR encounter with competent CYP8B1 using 1 U "
        "association scale. Borrow HSD3B7 sterol midpoint and turnover. "
        "Assume 1 U NADPH and oxygen half responses. Buffer protons "
        "and water and ignore uncoupling."
    )
    por: Stock = reads_amount(U)
    cyp: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reductant: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _paired = por * cyp / (1 * U + por + cyp)
    _occupied = _paired * substrate / (0.5 * U + substrate)
    convert = cycle(
        rate=turnover * _occupied * reductant / (1 * U + reductant) * oxygen / (1 * U + oxygen),
        per_cycle=[move(1, substrate, product), move(1, reductant, oxidized), spend(1, oxygen)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_available_por", U)
cyp = cell.stock(cytosol, "er_active_cyp8b1", U)
diol = cell.stock(cytosol, "er_7alpha_12alpha_dihydroxycholest_4_en_3_one", U)
route = SterolHydroxylation(por=active, cyp=cyp, substrate=product, product=diol,
                            reductant=nadph, oxidized=nadp, oxygen=oxygen)
# Measured: non-dividing primary human hepatocyte POR half-lives 73.75 and
# 79.141 h (Mathieson et al., PMID 29449567, row 3540, gene-level). Mean on
# a 10 min per T clock, replacing a borrowed 10 T lifetime. It pools free
# and P450-paired reductase, so it is a proxy for the available fraction.
# CYP8B1 has no row there and keeps the borrowed value.
retirement = 0.693147 / (76.4455 * 6 * T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, retirement * (1 * U), source="Assume unit available ER reductase."),
    degradation(active, retirement, source="Measured hepatocyte half-life, PMID 29449567 row 3540."),
    synthesis(cyp, 0 * U / T, source="Optional hepatic CYP8B1 pulse."),
    degradation(cyp, 0.1 / T, source="Borrow HSD3B7 10 T lifetime."),
)
# At fixed hepatic CYP8B1 compare HSD3B7 ketone remaining and NADPH
# available to CYP51A1. Each diol retains one C27 skeleton.
start: dict[Stock, Quantity] = {active: 1 * U, cyp: 0 * U, diol: 0 * U}
