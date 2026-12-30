"""A cytosolic oxoproline sink for reducing equivalents shared with LDH.

At matched NADH and pyruvate compare lactate production and NAD+
available to GAPDH with or without 4-oxo-L-proline. Each C5 reduction
regenerates one NAD+. Keep the cis product distinct from mitochondrial
trans-4-hydroxyproline and cytosolic trans-3-hydroxyproline.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class OxoprolineReduction(Component):
    source = (
        "Q9BUT1 RHEA:13601 in the reductive direction supported by "
        "human enzyme and HEK293T data in PMID 35150746. Apparent "
        "4-oxo-L-proline Km 483 micromolar at a local 1 mM/U. The "
        "60 micromolar NAD+ value from PMID 16380372 does not describe "
        "NADH here. Assume a 1 U NADH midpoint, buffered protons and "
        "1/T saturated turnover per site for the product-poor pulse. "
        "No conversion from measured seconds to simulation T."
    )
    enzyme: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme * reduced / (1 * U + reduced)
    reduce = cycle(rate=_capacity * ketone / (0.483 * U + ketone),
                   per_cycle=[move(1, ketone, alcohol), move(1, reduced, oxidized)],
                   publish_extent=True)


active = cell.stock(cytosol, "active_bdh2", U)
ketone = cell.stock(cytosol, "four_oxo_l_proline", U)
alcohol = cell.stock(cytosol, "cis_4_hydroxyproline", U)
reaction = OxoprolineReduction(enzyme=active, ketone=ketone, alcohol=alcohol,
                               reduced=nadh, oxidized=nad)
# BDH2 forms a 4-chain enzyme. Mature BDH2 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
bdh2_assembly = homomer(
    "BDH2", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=2 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q9BUT1 (BDH2), RHEA:13601. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# Final delivery supplies free BDH2 chains for the assembly route.
expression_birth = expression_sources.supply(
    "BDH2", bdh2_assembly.chain, 0.05 * U / T,
    source='Assume sustained unit BDH2 active sites.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    reaction,
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Assume 20 T mean lifetime, slow relative to turnover."),
)
start: dict[Stock, Quantity] = {active: 1 * U, ketone: 0 * U, alcohol: 0 * U}
start.update(expression_birth.start)
parts = (*parts, *bdh2_assembly.parts)
start.update(bdh2_assembly.start)
