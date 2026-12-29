"""P11182 GO:0043754 and GO:0006552. Human UniProt P11182
describes a lipoylated E2 core working with E1 and E3. Track active
BCKDH complexes as units, with DBT transferring the branched acyl
group to CoA. Pool decarboxylation and lipoyl recycling in the same
cycle. Six carbons enter as ketoisocaproate, five leave as isovaleryl
cargo and one as CO2. NAD+ is reduced during E3 recycling.

Assume rapid mitochondrial uptake coupled to oxidation, so the complex
competes with reverse BCAT1 for cytosolic ketoacid. No independent
matrix ketoacid reserve. At unit cofactors and enzyme match the
illustrative 0.5/T reverse transamination scale."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import proportional, share
from runs.contributions.l10_bcat1 import kic
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l10_idh3 import co2


class BranchedChainOxidation(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    kic: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    # PMID 3593587 gives KIC 0.61 against KIV 0.86 at equal Km on purified
    # human liver BCKDH, so scale this lumped turnover by 0.709, as
    # l03_matrix_kic scales the matrix KIC branch. See l03_bckdha.
    turnover = parameter(0.709 * 0.5 / (U * U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(kic, capacity=ceiling * kic, grant=proportional)
    oxidize = cycle(
        rate=turnover * active * kic * coa * nad,
        per_cycle=[spend(1, kic), spend(1, coa), spend(1, nad),
                   form(1, product), form(1, co2), form(1, nadh)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_bckdh", U)
product = cell.stock(matrix, "isovaleryl_coa", U)
reaction = BranchedChainOxidation(
    active=active,
    product=product,
    kic=kic,
    coa=coa,
    nad=nad,
    nadh=nadh,
    co2=co2,
)
# Measured: non-dividing primary human hepatocyte BCKDHA half-lives 124.84
# and 145.99 h (Mathieson et al., PMID 29449567, row 495, gene-level).
# Mean on a 10 min per T clock, replacing an assumed 10 T lifetime.
# BCKDHA stands for the whole complex here. BCKDHB and DBT have no row.
loss = 0.693147 / (135.415 * 6 * T)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, loss * (1 * U), source="Assume balanced supply at 1 U active enzyme."),
    degradation(active, loss, source="Measured hepatocyte half-life, PMID 29449567 row 495."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U,
    product: 0 * U,
}
