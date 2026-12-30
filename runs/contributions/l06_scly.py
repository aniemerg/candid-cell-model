"""Compare alanine available to LAT2 and AARS1 at equal free Sec input.
One lost free Sec contributes one alanine and one unassigned Se equivalent.
No charged tRNA participates, and the Se ledger carries no chemical form.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.bridge_supply import assemble_supply
from runs.contributions.l11_lat2 import alanine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SecRecycling(Component):
    source = (
        "Q96I15 rows 614606 and 614613 (activity and cytosol, TAS). "
        "PMID 1483038 supports human PLP-dependent alanine recovery. "
        "Count only PLP-loaded SCLY. Assume buffered reducing equivalents, "
        "no competing inhibitors, one turnover/T at saturation and half "
        "rate at 1 U free Sec. Omit subsequent selenium handling."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    selenium: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    salvage = cycle(
        rate=turnover * enzyme * (substrate / (substrate + 1 * U)),
        per_cycle=[move(1, substrate, returned), form(1, selenium)], publish_extent=True,
    )


active = cell.stock(cytosol, "scly_plp", U)
free = cell.stock(cytosol, "free_l_selenocysteine", U)
unassigned = cell.stock(cytosol, "unassigned_se_equivalents", U)
recovery = SecRecycling(enzyme=active, substrate=free, returned=alanine, selenium=unassigned)
supply = synthesis(active, 0.05 * U / T, source="Illustrative balanced holoenzyme input.")
loss = degradation(active, 0.05 / T, source="Assume 20 T active lifetime.")
parts: tuple[Component, ...] = (recovery, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, free: 0 * U, unassigned: 0 * U}


# Human SCLY, UniProtKB 2026_04 Q96I15. Release one free cytosolic chain per translation
# completion.
# UniProtKB Q96I15, RHEA:11632, inferred by similarity.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
scly_assembly, expression_birth = assemble_supply(
    parts, "SCLY", active, cytosol, ((1, 1, 2),),
    route="rapid", existing_message=True, shared=False,
    association=0.5 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="SCLY precursor loss is illustrative. UniProtKB Q96I15 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
