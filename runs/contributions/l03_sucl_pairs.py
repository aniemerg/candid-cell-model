"""R-HSA-70997, PMID 9765290. One common alpha chain per
mammalian heterodimer. SUCLA2 supplies ADP specificity and SUCLG2
supplies GDP specificity. Keep enzyme activity and bidirectional
stoichiometry in the two existing matrix pathways.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l10_sucla2 import active as adp_ligase
from runs.contributions.l03_suclg1 import active as gdp_ligase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class LigasePairing(Component):
    source = (
        "Assume folded matrix chains and one T pairing with unit "
        "beta supply. Equal association slopes. Neglect exchange "
        "after pairing. Keep assembled ligase turnover as defined "
        "by the respective pathways."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=k * alpha * beta,
                 per_cycle=[move(1, alpha, ready), spend(1, beta)], publish_extent=True)


common, adenine, guanine = (
    cell.stock(matrix, "unpaired_" + name, U) for name in ("suclg1", "sucla2", "suclg2")
)
parts: tuple[Component, ...] = (
    Access(pool=common).named("suclg1_partition"),
    LigasePairing(alpha=common, beta=adenine, ready=adp_ligase).named("sucla2_assembly"),
    LigasePairing(alpha=common, beta=guanine, ready=gdp_ligase).named("suclg2_assembly"),
)
# Replace a portion of the standing enzymes with unpaired chains.
# At limiting alpha compare shared succinate supply to SDH and
# GTP supply to PCK2. Sum both pairing extents plus free alpha
# for initial alpha. Total primary hepatocyte SUCLG1 half-lives
# 109.112 and 116.943 h (PMID 29449567 row 4688) do not resolve
# the free state. Assume negligible free loss during pairing.
start: dict[Stock, Quantity] = {s: 0 * U for s in (common, adenine, guanine)}
