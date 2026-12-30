"""Compare ASPG aspartate output and CAD entry at fixed Asn input.
Use a separate mature tRNA cohort from the pooled His/Asn Q reporter.
Count free plus charged tRNA and one AMP and PPi per charged product.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_aspg import asn
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class AsnCharging(Component):
    source = (
        "Reactome R-HSA-379996 cytosolic NARS1. Borrow WARS1 low-load "
        "coefficient 1/(U^3 T) with permissive magnesium. Track competent "
        "uncharged molecules for a single pulse. Assume 2/T shared access."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(amino, capacity=ceiling * amino, grant=proportional)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    charge = cycle(rate=activity * enzyme * amino * free * atp,
                   per_cycle=[spend(1, amino), spend(1, free), spend(1, atp),
                              form(1, charged), form(1, amp), form(1, ppi)], publish_extent=True)


active = cell.stock(cytosol, "active_nars1", U)
free = cell.stock(cytosol, "free_trna_asn", U)
charged = cell.stock(cytosol, "charged_trna_asn", U)
# NARS1 forms a 2-chain enzyme. Mature NARS1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
nars1_assembly = homomer(
    "NARS1", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB O43776 (NARS1), RHEA:11180. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# Final delivery supplies free NARS1 chains for the assembly route.
expression_birth = expression_sources.supply(
    "NARS1", nars1_assembly.chain, 0.025 * U / T,
    source='Borrow WARS1 supply for 0.5 U active sites.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    AsnCharging(enzyme=active, amino=asn, free=free, charged=charged, atp=atp_c, amp=amp, ppi=ppi),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow WARS1 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0.5 * U, free: 1 * U, charged: 0 * U}
start.update(expression_birth.start)
parts = (*parts, *nars1_assembly.parts)
start.update(nars1_assembly.start)
