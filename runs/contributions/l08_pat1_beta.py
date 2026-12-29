"""MAR06866, RHEA:29461. Choose intestinal apical SLC36A1,
separate from the lysosomal cohort. PMID 19074966 supports
beta-alanine uptake in PAT1-expressing oocytes at acidic pH.
Assume a permissive inward proton gradient in this short pulse,
negligible competing substrates and a finite luminal input.

Compare CARNS1 capture and ABAT delivery as exterior acid varies.
Use the common extracellular beta-alanine handle. Omit serum
CNDP1 in an intestinal scenario. Each entry transfers one proton
with one beta-alanine without changing totals across the two sides.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_cndp1 import beta as bath
from runs.contributions.l10_mct1 import h_in, h_out
from runs.contributions.l12_upb1 import beta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetaAlanineEntry(Component):
    source = (
        "Choose a low-affinity PAT1 comparison scale of 5 mM "
        "at 0.1 mM/U as in PAT2. Borrow lysosomal PAT1 1/T ceiling "
        "and assume independent proton activation at 1 U without pH mapping."
    )
    active: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(50 * U, within=(0.001, 1000))
    uptake = cycle(
        rate=turnover * active * external / (half + external) * donor / (1 * U + donor),
        per_cycle=[move(1, external, internal), move(1, donor, acceptor)], publish_extent=True,
    )


carrier = cell.stock(cytosol, "apical_pat1", U)
route = BetaAlanineEntry(active=carrier, external=bath, internal=beta, donor=h_out, acceptor=h_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional brush-border pulse."),
    degradation(carrier, 0.05 / T, source="Assume PAT1 illustrative 20 T residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
