"""Q02221 PMID 31155743, tissue isoforms PMC5448071.
Select a striated muscle cohort with COX7A1 and COX6A2
instead of the ubiquitous VIIa and VIa pair. Assume matched
expression in that context, without excluding mixed isoforms
in vivo. Keep downstream COX6B1 and COXFA4 steps shared.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_cox6a1 import Cox6aJoining, before_6a, ready3
from runs.contributions.l03_uqcrq import membrane_pulse
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


sixth = cell.stock(matrix, "inserted_cox6a2", U)
seventh = cell.stock(matrix, "inserted_cox7a1", U)
partial = cell.stock(matrix, "higd2a_co3_cox7a1", U)
delivery6, initial6 = membrane_pulse("cox6a2", sixth)
delivery7, initial7 = membrane_pulse("cox7a1", seventh)
# Assume the same effective 0.5/(U T) joining and sorting as
# ubiquitous forms. Do not transfer an ATP allostery estimate.
parts: tuple[Component, ...] = (
    *delivery6, *delivery7,
    Access(pool=before_6a).named("co3_viia_isoform_access"),
    Cox6aJoining(precursor=before_6a, subunit=seventh, product=partial).named("cox7a1_join"),
    Cox6aJoining(precursor=partial, subunit=sixth, product=ready3).named("cox6a2_join"),
)
# At fixed muscle VIIa vary VIa delivery and compare HIGD2A
# reuse. Every partial unit retains one CO3, HIGD2A and VIIa.
start: dict[Stock, Quantity] = {**initial6, **initial7, sixth: 0 * U, seventh: 0 * U, partial: 0 * U}
