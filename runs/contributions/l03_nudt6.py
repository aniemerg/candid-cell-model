"""P53370 isoform 1 RHEA:48868 PMID 37343711. Follow reported
human NADH diphosphatase activity, assuming access to matrix NADH.
Retain reduced nicotinamide mononucleotide separately from NMN.
AMP enters the matrix AK3 pool. Buffer metal, water and protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_oxidation import nadh
from runs.contributions.l03_rars2 import amp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NADHBreakdown(Component):
    source = (
        "P53370. Assume dilute NADH and slow hydrolysis, one twentieth "
        "of complex I oxidation at unit Q and equal active amounts. "
        "No mapping from total hepatocyte copies to competent sites."
    )
    enzyme: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    activity = parameter(0.05 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * enzyme * reduced,
                      per_cycle=[spend(1, reduced), form(1, monomer), form(1, amp)],
                      publish_extent=True)


active = cell.stock(matrix, "active_nudt6_isoform1", U)
nmnh = cell.stock(matrix, "nmnh", U)
parts: tuple[Component, ...] = (
    NADHBreakdown(enzyme=active, reduced=nadh, monomer=nmnh, amp=amp),
    synthesis(active, 0.05 * U / T, source="Assume unit mature matrix delivery balance."),
    degradation(active, 0.05 / T, source="Assume 20 T mean life as for NNT."),
)
# At equal NADH supply compare Q reduction and AMP use. NAD(H) plus
# NMNH conserves the nicotinamide moiety through this reaction.
start: dict[Stock, Quantity] = {active: 1 * U, nmnh: 0 * U}


# NUDT6 (UniProt P53370, RHEA:48868) supplies the matrix pool read by NADHBreakdown.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "NUDT6", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
