"""P23368 RHEA:12653. Follow oxidative NAD-dependent malate use at
fixed low fumarate and buffered divalent ions. PMC7847962 reports
cooperative malate response and ATP inhibition in human ME2. Count
active tetramer site equivalents. Binding of ATP is rapidly reversible
and negligible relative to bulk. No hydrolysis is coupled to ME2.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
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
        "ATP to resolve MDH2 competition. No conversion of mM to U."
    )
    enzyme: Stock = reads_amount(U)
    malate: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    pyruvate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _bound = malate * malate / (1 * U * U + malate * malate)
    _available = enzyme * (1 * U) / (1 * U + atp)
    oxidize = cycle(
        rate=turnover * _available * _bound * nad / (1 * U + nad),
        per_cycle=[spend(1, malate), move(1, nad, nadh), form(1, pyruvate), form(1, gas)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_me2_sites", U)
parts: tuple[Component, ...] = (
    MalateDecarboxylation(enzyme=active, malate=malate_m, nad=nad, atp=atp_m,
                          pyruvate=pyruvate, gas=co2, nadh=nadh),
    synthesis(active, 0.05 * U / T, source="Maintain one U assembled sites."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime, no hepatocyte hour mapping."),
)
# At fixed malate, compare PDH substrate delivery and MDH2 oxidation.
# Four carbons leave as three plus one and NAD(H) total is unchanged.
start: dict[Stock, Quantity] = {active: 1 * U}
