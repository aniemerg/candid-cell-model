"""A cytosolic oxoproline sink for reducing equivalents shared with LDH.

At matched NADH and pyruvate compare lactate production and NAD+
available to GAPDH with or without 4-oxo-L-proline. Each C5 reduction
regenerates one NAD+. Keep the cis product distinct from mitochondrial
trans-4-hydroxyproline and cytosolic trans-3-hydroxyproline.
"""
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
# BDH2 (UniProt Q9BUT1, RHEA:13601) supplies the cytosol pool read by OxoprolineReduction.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "BDH2", active, 0.05 * U / T,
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
