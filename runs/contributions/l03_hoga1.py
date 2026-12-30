"""One C5 hydroxyproline-derived pulse feeding matrix pyruvate.

R03 Q86XE5 rows 520801 and 520808 (IDA). PMID 21998747, Table 2,
human recombinant HOGA kinetics support saturable HOG cleavage. Use an
order-of-magnitude 10 micromolar affinity scale (the WT-like Y140F
comparison reports 8 micromolar). Assume the same local 100 micromolar
per U as FAHD1. Pool catalytically competent sites across oligomers and
ignore reverse condensation. Retain the C2 glyoxylate separately.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.bridge_supply import assemble_supply
from runs.contributions.l03_pdk4 import substrate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HOGCleavage(Component):
    source = (
        "Q86XE5 GO:0008700. Assume a maximal 0.25/T per active unit "
        "as for the other matrix pyruvate source FAHD1. No seconds-to-T mapping."
    )
    enzyme: Stock = reads_amount(U)
    hog: Stock = reads_amount(U)
    pyruvate: Stock = reads_amount(U)
    glyoxylate: Stock = reads_amount(U)
    turnover = parameter(0.25 / T, nonnegative=True)
    km = parameter(0.1 * U, nonnegative=True)
    split = cycle(
        rate=turnover * enzyme * hog / (km + hog),
        per_cycle=[spend(1, hog), form(1, pyruvate), form(1, glyoxylate)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_hoga1", U)
hog = cell.stock(matrix, "hydroxyoxoglutarate", U)
glyoxylate = cell.stock(matrix, "glyoxylate", U)
cleavage = HOGCleavage(enzyme=active, hog=hog, pyruvate=substrate, glyoxylate=glyoxylate)
# RH-35639. Measured: non-dividing primary human hepatocyte HOGA1
# half-lives 183.044 and 233.55 h (Mathieson et al., PMID 29449567, row
# 7059, gene-level). Mean on a 10 min per T clock, replacing a borrowed
# 20 T lifetime from FAHD1. It pools sites across oligomers, as this
# module's own counting does.
retirement = 0.693147 / (208.297 * 6 * T)
supply = synthesis(active, retirement * (1 * U), source="Assume steady delivery of active HOGA1 sites.")
loss = degradation(active, retirement, source="Measured hepatocyte half-life, PMID 29449567 row 7059.")
parts: tuple[Component, ...] = (cleavage, supply, loss)
# Synthetic pulse at the assumed half-saturation scale.
start: dict[Stock, Quantity] = {active: 1 * U, hog: 0.1 * U, glyoxylate: 0 * U}


# Human HOGA1, UniProtKB 2026_04 Q86XE5. Combine matrix entry and maturation into one
# effective transit.
# UniProtKB Q86XE5, RHEA:35639, inferred by similarity.
# Count 4 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
hoga1_assembly, expression_birth = assemble_supply(
    parts, "HOGA1", active, matrix, ((1, 1, 2), (2, 2, 4)),
    route="matrix", existing_message=True, shared=False,
    association=0.5 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="HOGA1 precursor loss is illustrative. UniProtKB Q86XE5 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
