"""CPX-6152 inferred R2SD, PMID 29844425. Compete for the existing
SPAG1:DNAAF2 pair and two RUVBL hexamers. Keep the human airway
single-ring WDR92 route (PMC8995097) separate. Assume the double
ring presents one SPAG1 TPR docking site to HSP90. Biochemistry
60, 2349 (2021) supports HSP recognition by a human SPAG1 TPR
domain variant but does not determine intact R2SD affinity.

At matched SPAG1 and RUVBL, compare WDR92 and FKBP8 recruitment
with increasing DNAAF2. Count six RUVBL1, six RUVBL2 and one
adaptor pair per double ring, plus two HSP90AA1 per tether.
Do not infer motor folding or ATP turnover from contact alone.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_dnaaf2 import pair
from runs.contributions.l02_r2t import DoubleRingR2T, ring
from runs.contributions.l02_r2tp_hsp90 import Rpap3Tether, empty
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DoubleRingR2SD(DoubleRingR2T):
    source = "Assume R2T double-ring kinetics on SPAG1:DNAAF2. Multiplicity unresolved."


class SpagTether(Rpap3Tether):
    source = "Assume RPAP3 encounter and 2 T residence scales on SPAG1. Tether protects assembly."


assembled = cell.stock(cytosol, "r2sd_double_ring", U)
tether = cell.stock(cytosol, "r2sd_hsp90aa1", U)
parts: tuple[Component, ...] = (
    DoubleRingR2SD(hexamer=ring, adaptor=pair, assembled=assembled),
    SpagTether(ring=assembled, dimer=empty, occupied=tether),
)
start: dict[Stock, Quantity] = {assembled: 0 * U, tether: 0 * U}
