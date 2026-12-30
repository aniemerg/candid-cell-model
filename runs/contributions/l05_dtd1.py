"""Two successive, stereospecific fates of a supplied tRNA-Tyr cohort.

Q8TEA8 GO:0051500 (IBA 869662) and yeast Dtd1 activity in extracts
(PMID 10766779) motivate hydrolysis of D-Tyr-tRNA, without importing
yeast rates. Human YARS1 EC 6.1.1.1 (UniProt A0A0S2Z4R1 reaction)
uses L-Tyr, not the released D-Tyr. Collapse activation and transfer.
Stop at charged tRNA. Water, protons and PPi disposal are implicit.
The optional cohort draws ATP from the same pool as cap recruitment.

Assume low substrate concentrations. At reference 1 U cosubstrates
and 0.25 U enzyme, either step runs at 0.5/T per available tRNA unit.
Assume balanced replacement over a 10 T mean lifetime for both enzymes.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.bridge_supply import assemble_supply
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l10_exchange import atp_c


class TyrEditing(Component):
    source = "Q8TEA8 GO:0051500 and YARS1 EC 6.1.1.1. Synthetic finite pulse."
    editor: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    error: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    d_tyr: Stock = reads_amount(U)
    l_tyr: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    removal = parameter(2 / (U * T), nonnegative=True)
    loading = parameter(2 / (U * U * U * T), nonnegative=True)
    edit = cycle(
        rate=removal * editor * error,
        per_cycle=[spend(1, error), form(1, free), form(1, d_tyr)], publish_extent=True,
    )
    recharge = cycle(
        rate=loading * ligase * free * l_tyr * atp,
        per_cycle=[spend(1, free), spend(1, l_tyr), spend(1, atp),
                   form(1, charged), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


dtd1 = cell.stock(cytosol, "active_dtd1", U)
yars1 = cell.stock(cytosol, "active_yars1", U)
error = cell.stock(cytosol, "d_tyr_trna_tyr", U)
free = cell.stock(cytosol, "free_trna_tyr", U)
d_tyr = cell.stock(cytosol, "d_tyrosine", U)
l_tyr = cell.stock(cytosol, "l_tyrosine", U)
charged = cell.stock(cytosol, "l_tyr_trna_tyr", U)
amp = cell.stock(cytosol, "amp", U)
ppi = cell.stock(cytosol, "pyrophosphate", U)
editing = TyrEditing(editor=dtd1, ligase=yars1, error=error, free=free, d_tyr=d_tyr,
                     l_tyr=l_tyr, charged=charged, atp=atp_c, amp=amp, ppi=ppi)
parts: tuple[Component, ...] = (editing, *(
    process for enzyme in (dtd1, yars1) for process in (
        synthesis(enzyme, 0.025 * U / T, source="Illustrative steady supply at 0.25 U."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss relative to editing."),
    )
))
start: dict[Stock, Quantity] = {
    dtd1: 0.25 * U, yars1: 0.25 * U, error: 0 * U, free: 0 * U, d_tyr: 0 * U,
    l_tyr: 1 * U, charged: 0 * U, amp: 0 * U, ppi: 0 * U,
}


# Human DTD1, UniProtKB 2026_04 Q8TEA8. Release one free cytosolic chain per translation
# completion.
# UniProtKB Q8TEA8, RHEA:13953, reviewed subunit annotation, PMID 15653697.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
dtd1_assembly, expression_birth = assemble_supply(
    parts, "DTD1", dtd1, cytosol, ((1, 1, 2),),
    route="rapid", existing_message=True, shared=False,
    association=0.5 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="DTD1 precursor loss is illustrative. UniProtKB Q8TEA8 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
