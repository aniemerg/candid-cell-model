"""P12074. Human module assignment PMC10398661. Select
the COX6A1-containing cohort outside striated muscle. One
COX7A2 (P14406 PMID 30030519) and one VIa subunit per CO3 module. Omit any direct regulatory effect
on catalysis and preserve the late HIGD2A exchange with COXFA4.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr
from runs.contributions.l03_timm23_sort import before_6a, ready3
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.contributions.l03_uqcrq import membrane_pulse
from runs.contributions.l03_uqcc6 import FinalSubunit
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class Cox6aJoining(FinalSubunit):
    source = (
        "Assume rapid insertion after outer passage and 0.5/(U T) "
        "joining as for UQCR11. Count stable chains in this pulse. "
        "Use occupancy order as bookkeeping within the CO3 module."
    )


message, engaged, cargo, outer = (
    cell.stock(cytosol, "cox6a1_" + name, U) for name in ("mrna", "ribosomes", "precursor", "tom_bound")
)
inserted = cell.stock(matrix, "inserted_cox6a1", U)
# Track COX7A2 separately from the COX7A2L supercomplex
# adaptor. Assume the same fast insertion after TOM and matched
# reservation kinetics. Exclude both chains from pooled imports.
seventh = cell.stock(matrix, "inserted_cox7a2", U)
with_seventh = cell.stock(matrix, "higd2a_co3_cox7a2", U)
delivery7, initial7 = membrane_pulse("cox7a2", seventh)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cargo).named("translate_cox6a1"),
    TomTransit(pore=free, cargo=cargo, engaged=outer, delivered=inserted).named("cox6a1_passage"),
    *delivery7,
    Cox6aJoining(precursor=before_6a, subunit=seventh, product=with_seventh).named("cox7a2_join"),
    Cox6aJoining(precursor=with_seventh, subunit=inserted, product=ready3),
)
# At matched CO3 vary COX6A1. Track free HIGD2A and late IV.
# Include one HIGD2A in before_6a as well as in ready3.
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, cargo, outer, inserted)}
# Low COX7A2 retains HIGD2A before VIa recruitment. Each
# with_seventh holds one imported VIIa chain and one CO3.
start.update(initial7)
start.update({seventh: 0 * U, with_seventh: 0 * U})
