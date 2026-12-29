"""A conditional ZNF307 response on the existing MDM2 output.

Q969J2 PMID 17910948 reports increased MDM2 transcription in
cell-line expression studies. Treat nuclear ZKSCAN4 as an effective
input with unknown intermediates, leaving direct promoter binding
unassigned. Assume the permissive response is available only on
the transcriptionally competent MDM2 fraction. No response assigned
to NACC2-NuRD silenced sites, and no inference about p53 abundance.

At 0.001 U promoter weight and matched NACC2 compare absent and
present factor. Allow at most another 0.001 U from the residual
Pol II allocation. Track MDM2 message, ribosome use and delivery
to the pore. The promoter balance and single RNA source are unchanged.
The signal returns unchanged and only its own turnover depletes it.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import protein_turnover as pt
from runs.contributions import l07_nacc2 as mdm
from runs.nuclear_inventory import cell, nucleus


class ZnfResponse(Component):
    source = "PMID 17910948. Assume saturating twofold ceiling with 1 U midpoint, no reporter fold transfer."
    factor: Stock = reads_amount(U)
    output: Flow = reads_flow(U / T)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    induce = control(target=output, replace=output.baseline * (1 + factor / (midpoint + factor)))


factor = cell.stock(nucleus, "available_zkscan4", U)
template, = (p for p in mdm.parts if isinstance(p, mdm.MdmTemplate))
start: dict[Stock, Quantity] = {factor: 0 * U}
parts: tuple[Component, ...] = (
    pt.synthesis(factor, 0 * U / T, source="Optional nuclear ZNF307 pulse."),
    pt.degradation(factor, 0.1 / T, source="Assume 10 T nuclear lifetime."),
    ZnfResponse(factor=factor, output=template.transcribe),
)
