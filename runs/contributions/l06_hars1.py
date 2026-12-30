"""Compare CARNS1 dipeptide output at fixed histidine and beta-alanine.
Supply mature His acceptors distinct from the pooled Q reporter with
no presumed charging advantage from BCDIN3D (PMID 28119416).
Count free plus charged tRNA and one AMP and PPi per charged product.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l11_carns1 import his
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HisCharging(Component):
    source = (
        "Reactome R-HSA-379844 cytosolic HARS1. Borrow WARS1 low-load "
        "coefficient 1/(U^3 T) with permissive magnesium. Track competent "
        "uncharged molecules for a single pulse."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    charge = cycle(rate=activity * enzyme * amino * free * atp,
                   per_cycle=[spend(1, amino), spend(1, free), spend(1, atp),
                              form(1, charged), form(1, amp), form(1, ppi)], publish_extent=True)


active = cell.stock(cytosol, "active_hars1", U)
free = cell.stock(cytosol, "free_trna_his", U)
charged = cell.stock(cytosol, "charged_trna_his", U)
# HARS1 forms a 2-chain enzyme. Mature HARS1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
hars1_assembly = homomer(
    "HARS1", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.1 / T,
    source=("UniProtKB P12081 (HARS1), RHEA:17313. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    HisCharging(enzyme=active, amino=his, free=free, charged=charged, atp=atp_c, amp=amp, ppi=ppi),
    synthesis(hars1_assembly.chain, 0.025 * U / T, source="Borrow WARS1 supply for 0.5 U active sites."),
    degradation(active, 0.05 / T, source="Borrow WARS1 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0.5 * U, free: 1 * U, charged: 0 * U}
parts = (*parts, *hars1_assembly.parts)
start.update(hars1_assembly.start)
