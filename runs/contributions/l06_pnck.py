"""Compare beta kinase supply with the direct CAMK1 input held absent
in the neuronal scenario. Follow shared cap occupancy and MAP1B starts.
Both kinase routes transfer one ATP phosphate into the same scaffold pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_camk1 import marked
from runs.contributions.l06_eif4g3 import free
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class NeuronalCamkiBeta(Component):
    source = (
        "PMID 22514323 hippocampal neurons, cap-dependent translation "
        "sensitive to beta and gamma CaMKI depletion. The alpha input "
        "represents the separate biochemical comparison. Assume direct "
        "PNCK action by family analogy to PMID 14507913, with the same "
        "effective 1/(U^2 T). Isoform-specific catalysis remains uncertain."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * kinase * substrate * atp,
                     per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_pnck_cam", U)
parts: tuple[Component, ...] = (
    NeuronalCamkiBeta(kinase=active, substrate=free, product=marked, atp=atp_c, adp=adp_c),
    synthesis(active, 0 * U / T, source="Optional preactivated neuronal cohort only."),
    degradation(active, 0.1 / T, source="Borrow CaMKI 10 T active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
