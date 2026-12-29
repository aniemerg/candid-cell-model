"""P23368 RHEA:12653. Follow oxidative NAD-dependent malate use at
variable fumarate and buffered divalent ions. PMC7847962 reports
cooperative malate response and ATP inhibition in human ME2. Count
active tetramer site equivalents. Binding of ATP is rapidly reversible
and negligible relative to bulk. No hydrolysis is coupled to ME2.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_sdhb import fumarate
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l03_pdk4 import substrate as pyruvate
from runs.contributions.l03_slc25a1 import malate_m
from runs.contributions.l10_exchange import atp_m
from runs.contributions.l10_idh3 import co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MalateDecarboxylation(Component):
    source = (
        "Illustrative Hill slope two for malate and unit midpoints for "
        "malate, ATP and NAD. Assume one turnover/T at saturation without "
        "ATP to resolve MDH2 competition. Only fumarate uses a measured activation scale."
    )
    enzyme: Stock = reads_amount(U)
    malate: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    fumarate: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    pyruvate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    # R-HSA-9012268, PMC1317662. Purified human WT fumarate
    # activation midpoint falls from 2.1 to 1.1 mM with rising
    # malate. Interpolate at 1 U malate. Assume 0.1 mM/U as
    # for matrix OAA and a twofold sensitization limit. Treat
    # fumarate occupancy as negligible relative to free supply.
    _half = 11 * U + 10 * U * (1 * U) / (1 * U + malate)
    _activated = fumarate / (_half + fumarate)
    _km = (1 * U) / (1 + _activated)
    _bound = malate * malate / (_km * _km + malate * malate)
    _available = enzyme * (1 * U) / (1 * U + atp)
    oxidize = cycle(
        rate=turnover * _available * _bound * nad / (1 * U + nad),
        per_cycle=[spend(1, malate), move(1, nad, nadh), form(1, pyruvate), form(1, gas)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_me2_sites", U)
# Measured: non-dividing primary human hepatocyte ME2 half-lives 76.72 and
# 73.261 h (Mathieson et al., PMID 29449567, row 2603, gene-level). Mean on
# a 10 min per T clock, replacing an assumed 20 T lifetime. It pools the
# tetramer with any free chain, so it is a proxy for assembled sites.
loss = 0.693147 / (74.9905 * 6 * T)
parts: tuple[Component, ...] = (
    MalateDecarboxylation(enzyme=active, fumarate=fumarate, malate=malate_m, nad=nad, atp=atp_m,
                          pyruvate=pyruvate, gas=co2, nadh=nadh),
    synthesis(active, loss * (1 * U), source="Maintain one U assembled sites."),
    degradation(active, loss, source="Measured hepatocyte half-life, PMID 29449567 row 2603."),
)
# At fixed malate, compare PDH substrate delivery and MDH2 oxidation.
# Four carbons leave as three plus one and NAD(H) total is unchanged.
start: dict[Stock, Quantity] = {active: 1 * U}
