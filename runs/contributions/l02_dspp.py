"""R-HSA-4086132. Recombinant mouse DSPP cleavage by BMP1 isoforms
(PMID 20079836) yields DSP and DPP. PMID 22134916 studies immobilized
DPP contacts in mesenchymal cells. Model an optional dental matrix
with retained DPP and preassembled alphaVbeta1. Pool BMP1 isoforms.
Count one DSP per DPP including DPP in adhesions. Assume accessible
phosphorylated ligand with calcium buffered. Ignore mineral deposition.

Compare DMP1 contact as DSPP increases. The distinct receptors recruit
the same talin stock. Count both engaged and bound toward receptor
and talin totals. Omit feedback on precursor production.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_pcolce2 import bmp1
from runs.contributions.l02_tenascin import TenascinContact
from runs.contributions.l12_krit1 import TalinAttachment, filament, talin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DSPPProcessing(Component):
    source = "PMID 20079836. Assume BMP1 activity 1/(U T) like DMP1 with rapid DPP retention."
    protease: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    dpp: Stock = reads_amount(U)
    dsp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=activity * protease * precursor,
                per_cycle=[move(1, precursor, dpp), form(1, dsp)], publish_extent=True)


class DPPContact(TenascinContact):
    source = "PMID 22134916. Borrow 1/(U T) capture, 2 T residence and 3/T receptor access."


dspp, dpp, dsp, receptor, engaged, adhesion = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "matrix_dspp", "matrix_dpp", "matrix_dsp", "surface_itgav_itgb1",
        "itgav_itgb1_talin", "dpp_itgav_itgb1_talin",
    )
)
parts: tuple[Component, ...] = (
    DSPPProcessing(protease=bmp1, precursor=dspp, dpp=dpp, dsp=dsp),
    TalinAttachment(tracks=filament, tail=receptor, talin=talin,
                    attached=engaged).named("alphavbeta1_talin"),
    DPPContact(site=dpp, engaged=engaged, adhesion=adhesion),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
