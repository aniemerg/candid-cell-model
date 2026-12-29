"""Sterol-responsive SQLE renewal between squalene and the LSS substrate.

R-HSA-2426151. PMID 12083769 (human squalene epoxidase 5' flank,
reporter assays) maps cholesterol sensitivity to -264/-230 with one
consensus SRE and a second active region at -207/-192 with an NF-Y
site. SREBP-2 overexpression raised transcription from the SRE.
The abstract gives no fold change and does not show that both
sites are required. Select SREBP2 as the measured factor. The
SREBP1a alternative rests on an expression array in muscle cells
(PMID 18559965) and the pooled mature SREBP1 stock does not resolve
1a, so it is left out and unknown, not zero. Reuse the SC5D form:
NF-Y first as an assumption, then one dimer footprint.

Compare nuclear SREBP2 at fixed NF-Y, squalene, NADPH and oxygen.
Induced message raises the existing effective ER SQLE supply in
l11_fdft1. Follow squalene left behind by FDFT1 and delivery of
2,3-epoxysqualene to LSS. Each epoxidation still spends one NADPH
and one oxygen and keeps C30. Count one trimer in primed or bound
and two SREBP2 chains in bound. The twofold supply ceiling is
borrowed and assumed. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions import l11_fdft1 as target
from runs.contributions.l07_sc5d import nfy_response


parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = nfy_response("sqle", target.parts, target.sqle)
