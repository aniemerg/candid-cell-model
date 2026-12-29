"""Human-GEM MAR01449. Compare AACS substrate through PXMP2 with
and without a finite peroxisomal (S)-HMG-CoA pulse. C6 becomes C4+C2
with CoA retained on C2. Local substrate origin remains unresolved.
Do not import mitochondrial or ER thioester by assumption.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_acot4 import acetyl, peroxisome
from runs.contributions.l08_pxmp2_ketone import local
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PeroxisomalHMGCL(Component):
    source = (
        "PMID 7527399 human liver peroxisomal 5.6% of total lyase activity. "
        "Assume remaining 94.4% mitochondrial and equal specific activity, "
        "so set 0.0593 U relative to l06_auh 1 U. Borrow dilute cleavage "
        "and buffered metal. Whole hepatocyte hours and copies (PMIDs "
        "29449567, 35579278) lack form-specific conversion to T and U."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    c2: Stock = reads_amount(U)
    c4: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    split = cycle(rate=activity * enzyme * substrate,
                  per_cycle=[move(1, substrate, c2), form(1, c4)], publish_extent=True)


enzyme = cell.stock(peroxisome, "active_hmgcl", U)
hmg = cell.stock(peroxisome, "s_hmg_coa", U)
route = PeroxisomalHMGCL(enzyme=enzyme, substrate=hmg, c2=acetyl, c4=local)
parts: tuple[Component, ...] = (
    route,
    synthesis(enzyme, 0.00593 * U / T, source="Assume balanced delivery to liver peroxisomes."),
    degradation(enzyme, 0.1 / T, source="Borrow mitochondrial lyase 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 0.0593 * U, hmg: 0 * U}
