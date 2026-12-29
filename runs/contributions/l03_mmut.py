"""Restore active MMUT sites before the existing succinyl-CoA supply step.

R03 P22033 row 204971 (cobalamin binding, IDA). PMID 35589199 describes
human MMAB and MMAA contributions to cofactor delivery. Count one U per
catalytic site, so one loaded site contains one adenosylcobalamin. Treat
chaperone availability as effective delivery capacity, ignoring nucleotide
cycling, repair and loss of the cofactor after loading over the short pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_propionyl import mmut
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MutaseLoading(Component):
    source = (
        "PMID 35589192, mitochondrial delivery after adenosylation. "
        "Count transfer-ready cofactor separately from apo sites. Assume "
        "0.5/T loading at unit inputs to compare with the existing 0.5/T "
        "substrate conversion at unit holoenzyme. Neither rate is measured."
    )
    capacity: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    load = cycle(
        rate=transfer * capacity * apo * cofactor,
        per_cycle=[spend(1, apo), spend(1, cofactor), form(1, holo)],
        publish_extent=True,
    )


apo = cell.stock(matrix, "apo_mmut_sites", U)
cofactor = cell.stock(matrix, "transfer_ready_adenosylcobalamin", U)
capacity = cell.stock(matrix, "mmaa_delivery_capacity", U)
loading = MutaseLoading(capacity=capacity, apo=apo, cofactor=cofactor, holo=mmut)
supply = synthesis(capacity, 0.05 * U / T, source="Assume balanced MMAA delivery at 1 U.")
loss = degradation(capacity, 0.05 / T, source="Illustrative lifetime 20 T, slow versus loading.")
parts: tuple[Component, ...] = (loading, supply, loss)
# Reference sites already loaded in l10_propionyl. Move 1 U from mmut to
# apo to compare different cofactor supplies with the same total sites.
# Follow mutase.convert.total as cumulative input to succinyl-CoA ligase.
start: dict[Stock, Quantity] = {apo: 0 * U, cofactor: 1 * U, capacity: 1 * U}
