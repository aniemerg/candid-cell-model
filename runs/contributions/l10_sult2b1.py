"""Optional ER-accessible cholesterol pulse in a hepatic-like background.

Use the cholesterol made by l02_sc5d. One sterol goes either to sulfate or
via CYP7A1 to l11_hsd3b7. Compare HSD3B7 conversion with an equal NADPH
pulse and different cytosolic PAPS. No exchange with the separate Golgi
sulfation donor is assumed. Simultaneous enzyme expression and equal access
to the same sterol cohort are hypotheses. No conversion to membrane mol%.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l11_hsd3b7 import substrate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SterolPartition(Component):
    source = (
        "R03 O00204 GO:0051922 EXP 12001–2. PMCID PMC6094445 assayed human "
        "SULT2B1b on cholesterol, motivating the b isoform. CYP7A1 PMID "
        "12077124 supplies 7alpha-hydroxycholesterol. Assume one NADPH via "
        "implicit reductase, oxygen and protons buffered. Equal illustrative "
        "low-occupancy rates for a 2 T wait per route at unit inputs."
    )
    transferase: Stock = reads_amount(U)
    hydroxylase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    hydroxylated: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    oxidation = parameter(0.5 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(free, capacity=ceiling * free, grant=proportional)
    sulfation = cycle(
        rate=transfer * transferase * free * donor,
        per_cycle=[move(1, free, sulfate), move(1, donor, spent)], publish_extent=True,
    )
    hydroxylation = cycle(
        rate=oxidation * hydroxylase * free * reduced,
        per_cycle=[move(1, free, hydroxylated), move(1, reduced, oxidized)], publish_extent=True,
    )


sult2b1 = cell.stock(cytosol, "active_sult2b1b", U)
cyp7a1 = cell.stock(cytosol, "er_active_cyp7a1", U)
paps = cell.stock(cytosol, "paps", U)
pap = cell.stock(cytosol, "pap", U)
sulfate = cell.stock(cytosol, "cholesterol_sulfate", U)
branch = SterolPartition(
    transferase=sult2b1, hydroxylase=cyp7a1, free=cholesterol, donor=paps, spent=pap,
    sulfate=sulfate, reduced=nadph, oxidized=nadp, hydroxylated=substrate,
)
parts: tuple[Component, ...] = (
    branch,
    *(part for enzyme in (sult2b1, cyp7a1) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume matched supply including maturation."),
        degradation(enzyme, 0.05 / T, source="Assume 20 T mean lifetime, slow relative to sterol pulse."),
    )),
)
# Synthetic donor input with no earlier product. Cholesterol starts upstream.
start: dict[Stock, Quantity] = {sult2b1: 1 * U, cyp7a1: 1 * U, paps: 1 * U, pap: 0 * U, sulfate: 0 * U}
