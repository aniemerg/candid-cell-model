"""Matrix malyl-CoA hydrolysis returns both malate and CoA to shared pools.

The C4 product enters the SLC25A1 counter-exchange pool. Free CoA can
support PDH. Keep this reaction separate from citramalyl-CoA cleavage,
which would generate acetyl-CoA and pyruvate.
"""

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
supply = synthesis(active, 0.1 * U / T, source="Effective import and assembly balance at one U.")
loss = degradation(active, 0.1 / T, source="Assume a 10 T lifetime longer than tracer clearance.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# Optional pre-existing thioester includes its own bound CoA.
start: dict[Stock, Quantity] = {active: 1 * U, ester: 0 * U}


# CLYBL (UniProt Q8N0X4, RHEA:22612) supplies the matrix pool read by MalylHydrolysis.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Direct one chain to the free
# pool before assembly of 3 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "CLYBL", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
