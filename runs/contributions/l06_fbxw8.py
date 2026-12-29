"""Compare available IRS1, PI3K capture and proteasome demand after
S6K1 activation. One IRS1 per committed, tagged and occupied state.
Reuse TRIM72 pathway endpoints for the same client after tagging.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_tns2 import bare
from runs.contributions.l05_bdnf_s6 import active as s6k1
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_trim72 import tagged
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class IRS1Priming(Component):
    source = (
        "PMID 18498745 and PMC3504788 reconstituted IRS1 fragment "
        "ubiquitination after S6K1 treatment. Use RPS6KB1 specifically. "
        "No S6K2 turnover inferred. Assume permissive background marks "
        "and one last serine transfer on Y612-free IRS1 biases it into "
        "the disposal cohort. Borrow 1/(U^2 T) S6K transfer. Short "
        "pulse without dephosphorylation of the terminal mark."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * substrate * atp,
                 per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


primed, ligase, bound = (
    cell.stock(cytosol, name, U) for name in ("irs1_fbxw8_eligible", "active_cul7_fbxw8", "cul7_fbxw8_irs1")
)
# Borrow FEM1A reversible recognition and one precharged package per
# committed client. l12_insrr owns access to the unmarked IRS1 pool.
parts: tuple[Component, ...] = (
    IRS1Priming(kinase=s6k1, substrate=bare, product=primed, atp=atp_c, adp=adp_c),
    Recognition(free=ligase, client=primed, complexed=bound, donor=donor, tagged=tagged).named("fbxw8_irs1_capture"),
    Access(pool=ligase).named("cul7_fbxw8_access"),
    Access(pool=bound).named("cul7_irs1_access"),
    synthesis(ligase, 0 * U / T, source="Optional supply of assembled CUL7-SKP1-RBX1-FBXW8."),
    degradation(ligase, 0.1 / T, source="Borrow TRIM72 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (primed, ligase, bound)}
