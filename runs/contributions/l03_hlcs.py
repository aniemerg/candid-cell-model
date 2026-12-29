"""P50747. PMID 10590022 and UniProt list WT apparent biotin Km
224 nM and Vmax 143.9 pmol/min/mg. PMC3265863 separates adenylation
and transfer to human biotin carrier domains. Choose PCCA on the
matrix side, assuming an available mitochondrial HLCS fraction and
already imported apo sites. No pre-import biotinylation counted.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_pccb import alpha
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PccaBiotinylation(Component):
    source = (
        "Use 1 U biotin = 224 nM for sensitivity, borrowing the overall "
        "Km only as an activation scale. No enzyme mass conversion. "
        "Choose unit ATP half response, 1/T maximum activation and "
        "1 T transfer at unit PCCA, similar to PCCB pairing. Protect "
        "ligase while occupied. Limit competing free exits to 2/T."
    )
    ligase: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    biotin: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    half = parameter(1 * U, nonnegative=True)
    activation = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ligase, capacity=limit * ligase, grant=proportional)
    adenylate = cycle(
        rate=activation * ligase * biotin / (half + biotin) * atp / (1 * U + atp),
        per_cycle=[spend(1, biotin), spend(1, atp), spend(1, ligase), form(1, bound), form(1, ppi)],
    )
    attach = cycle(
        rate=transfer * bound * apo,
        per_cycle=[spend(1, bound), spend(1, apo), form(1, holo), form(1, amp), form(1, ligase)],
        publish_extent=True,
    )


active, bound, biotin, apo = (
    cell.stock(matrix, name, U) for name in
    ("free_hlcs", "hlcs_biotinyl_amp", "biotin", "apo_pcca")
)
route = PccaBiotinylation(ligase=active, bound=bound, biotin=biotin, apo=apo,
                          holo=alpha, atp=atp_m, amp=amp, ppi=ppi)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume balanced unit matrix HLCS pool."),
    degradation(active, 0.05 / T, source="Borrow free PCCB lifetime 20 T."),
)
# Move six initial alpha units to apo and supply matching PCCB.
# Biotin remaining + bound + free holo alpha + six per newly assembled
# PCC is fixed. PPi made before transfer can exceed released AMP.
start: dict[Stock, Quantity] = {active: 1 * U, bound: 0 * U, biotin: 0 * U, apo: 0 * U}
