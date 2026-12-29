"""CPX-8302 human ABCB10-ABCB7-FECH complex. ABCB7 keeps FECH stable.

Complex Portal CPX-8302 (ECO:0000353, human table line 1336): two
each of ABCB7 O75027, FECH P22830 and ABCB10 Q9NRK6, with two
[2Fe-2S]. PMID 30765471 (Maio 2019, human cell lines with inducible
ABCB7 knockdown, crosslinking and mass spectrometry): a FECH dimer
bridges an ABCB7 homodimer and an ABCB10 homodimer, binding near
their nucleotide-binding domains. Depleting ABCB7 lowered FECH
stability and heme synthesis and cost mitochondrial Fe-S proteins.

What crosses which membrane. Nothing new. ABCB7 already exports a
glutathione-coordinated [2Fe-2S] from matrix to cytosol across the
inner membrane in l03_abcb7, and ABCB10 exports biliverdin in
l03_abcb10. No substrate is established for the three-protein
complex itself, so none is added. Both transporters keep working
while bridged. No change in their ATPase is assumed.

What the assembly changes here is FECH lifetime. The route that
sees it: heme b formation in l03_fech, hence heme for CYC1, the
SDHC:SDHD anchor and COX10, and the matrix Fe2+ that heme formation
shares with Fe-S assembly in l01_niaufx. Less ABCB7, fewer competent
FECH sites, less heme, more iron left for clusters.

ABCB10 is the other bridged partner. The paper reports no FECH
stability change on its loss, so it does not enter the rate. The two
structural [2Fe-2S] of the FECH dimer stay preloaded as in l03_fech.
Niu PMID 35579278 EV2 Tab3: FECH 9.21e5 (row 3819) and ABCB7 1.83e5
(row 2520) copies per hepatocyte, five FECH chains per ABCB7 chain.
On that count most FECH is unbridged at any instant. No U scale is
taken. Mathieson PMID 29449567 Data 2 rows 1638, 17 and 16 give
FECH 106 to 114 h, ABCB7 161 to 168 h and ABCB10 220 to 285 h. The
assumed 20 T clock of l03_fech is kept so the default is unchanged.
Implemented, not executed.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from cellmodel.expr import Parameter
from runs.contributions.l03_abcb7 import active as abcb7
from runs.contributions.l03_fech import active as fech
from runs.protein_turnover import Degradation


class BridgedLoss(Degradation):
    source = (
        "Assumed rapid, nondepleting occupancy of FECH by ABCB7 dimers "
        "with a 1 U midpoint. Unbridged FECH is lost at 0.1/T and "
        "bridged FECH is protected, a limiting case. At the default "
        "one U of ABCB7 this gives the 0.05/T that l03_fech used "
        "before. PMID 30765471 gives the direction only. The midpoint "
        "absorbs the unknown affinity and the excess of FECH over "
        "ABCB7. ABCB7 is read, not spent."
    )
    protein: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    rate: Parameter = parameter(0.1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    degrade: Flow = flow(
        source=protein, target=external("protein_fragments"),
        rate=rate * protein * half / (half + partner), publish_total=True,
    )


parts: tuple[Component, ...] = (
    BridgedLoss(protein=fech, partner=abcb7).named("l03b_fech_bridged_loss"),
)
# No new stock. Illustrative: lower ABCB7 supply in l03_abcb7 at fixed
# protoporphyrin IX and compare competent FECH sites, heme b delivered
# and matrix Fe2+ left for cluster assembly.
start: dict[Stock, Quantity] = {}
