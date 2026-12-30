"""Track NAD diverted from LDH4 into the cytosolic NADP cycle.
Each phosphorylation keeps the nicotinamide nucleotide oxidized.
Reduction requires a separate source of electrons before GSR or TXNRD1
can use the product. Do not include matrix NADK2 in this balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadp
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.oligomerization import homomer
from runs.protein_turnover import degradation


class CytosolicNadKinase(Component):
    source = (
        "O95544 RHEA:18629 R-HSA-197198. PMID 11594753 recombinant "
        "human NAD kinase apparent Km 3.3 mM ATP and 0.54 mM NAD+. "
        "Assume 1 mM/U locally, permissive Mg and separable saturation. "
        "Illustrative maximum 1/T per active site, with 0.1 U sites "
        "to allow partial conversion during the pulse. Protons buffered."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    nad_km = parameter(0.54 * U, within=(0.001, 1000))
    atp_km = parameter(3.3 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * kinase * substrate / (nad_km + substrate) * donor / (atp_km + donor)
    phosphorylate = cycle(rate=_rate,
                          per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True)


active = cell.stock(cytosol, "active_nadk", U)
# Human NADK, UniProtKB O95544, RHEA:18629.
# PDB 8KGC biological assembly 1 is an author-assigned 4-mer.
# Keep the original delivery route and mature start. Count one competent
# site per assembled chain. Assembly order and all rate scales are assumed.
nadk_assembly = homomer(
    "NADK", cytosol, active, ((1, 1, 2), (2, 2, 4)), particles=False,
    association=0.5 / (U * T), dissociation=0.025 / T,
    occupancy=0 / U, loss=0.01 / T,
    source="PDB 8KGC biological assembly 1 is an author-assigned 4-mer. Precursor turnover is assumed.",
)
expression_birth = expression_sources.supply(
    "NADK", nadk_assembly.chain, 0.005 * U / T,
    source='Assume 0.1 U steady active sites.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    CytosolicNadKinase(kinase=active, substrate=nad, product=nadp, donor=atp_c, spent=adp_c),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Illustrative 20 T mean active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0.1 * U}
start.update(expression_birth.start)
parts = (*parts, *nadk_assembly.parts)
start.update(nadk_assembly.start)
