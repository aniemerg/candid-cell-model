"""Partition shared PRPP between quinolinate conversion and salvage.

Supply quinolinate at equal PRPP input. Compare NMNAT1 ternary loading
and HPRT1 use with QPRT active or absent. One C7 acid and one C5 donor
yield C11 NaMN plus CO2 and PPi. Assume rapid nuclear exchange with
l10_nmnat1 and l12_nampt. Ignore protons and buffer Mg.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.bridge_supply import assemble_supply
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_nmnat1 import namn
from runs.contributions.l12_nampt import prpp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class QuinolinateTransfer(Component):
    source = (
        "Q15274 RHEA:12733 in NaMN-forming direction. PMID 17868694 "
        "purified human QPRT at pH 7.2, apparent quinolinate Km 21 "
        "micromolar at 0.1 mM PRPP versus 23 at 0.3 mM. Use the first "
        "at local 100 micromolar/U in a low-PRPP pulse. Assume 1 U "
        "donor midpoint and 1/T turnover per assembled active site. "
        "Do not extrapolate to excess PRPP inhibition."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme * donor / (1 * U + donor)
    convert = cycle(rate=_capacity * acid / (0.21 * U + acid),
                    per_cycle=[spend(1, acid), move(1, donor, product),
                               form(1, gas), form(1, diphosphate)], publish_extent=True)


active = cell.stock(cytosol, "active_qprt_sites", U)
acid = cell.stock(cytosol, "quinolinate", U)
reaction = QuinolinateTransfer(enzyme=active, acid=acid, donor=prpp, product=namn, gas=gas, diphosphate=ppi)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Assume sustained one U of assembled QPRT sites."),
    degradation(active, 0.05 / T, source="Borrow 20 T PRPS2 active lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, acid: 0 * U}


# Human QPRT, UniProtKB 2026_04 Q15274. Release one free cytosolic chain per translation
# completion.
# UniProtKB Q15274, RHEA:12733, reviewed subunit annotation, PMID 17868694, PMID 24038671,
# PMID 26805589.
# The reported organization contains 3 groups of 2 chains.
# Count 6 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
qprt_assembly, expression_birth = assemble_supply(
    parts, "QPRT", active, cytosol, ((1, 1, 2), (2, 2, 4), (2, 4, 6)),
    route="rapid", existing_message=True, shared=False,
    association=1 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="QPRT precursor loss is illustrative. UniProtKB Q15274 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
