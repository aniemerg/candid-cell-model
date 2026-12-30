"""Matrix malyl-CoA hydrolysis returns both malate and CoA to shared pools.

The C4 product enters the SLC25A1 counter-exchange pool. Free CoA can
support PDH. Keep this reaction separate from citramalyl-CoA cleavage,
which would generate acetyl-CoA and pyruvate.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_slc25a1 import malate_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MalylHydrolysis(Component):
    source = (
        "Q8N0X4 row 535701 IDA, annotated input CHEBI:57317 and output "
        "CHEBI:15589. Human UniProt Q8N0X4 Function, PMID 40108300, "
        "identifies the malyl-CoA thioesterase activity. One malate and "
        "one CoA per thioester, water and protons buffered. Assume low "
        "substrate occupancy with 1 T clearance at one U active complex. "
        "No transfer of kinetic constants from other CLYBL substrates."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    malate: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    clearance = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=clearance * enzyme * ester,
        per_cycle=[move(1, ester, malate), form(1, released)], publish_extent=True,
    )


active = cell.stock(matrix, "active_clybl", U)
ester = cell.stock(matrix, "malyl_coa", U)
reaction = MalylHydrolysis(enzyme=active, ester=ester, malate=malate_m, released=coa)
# CLYBL forms a 3-chain enzyme. Mature CLYBL counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
clybl_assembly = homomer(
    "CLYBL", matrix, active, ((1, 1, 2), (1, 2, 3)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q8N0X4 (CLYBL), RHEA:22612. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(clybl_assembly.chain, 0.1 * U / T, source="Effective import and assembly balance at one U.")
loss = degradation(active, 0.1 / T, source="Assume a 10 T lifetime longer than tracer clearance.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# Optional pre-existing thioester includes its own bound CoA.
start: dict[Stock, Quantity] = {active: 1 * U, ester: 0 * U}


# CLYBL delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "CLYBL", clybl_assembly.chain, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *clybl_assembly.parts)
start.update(clybl_assembly.start)
