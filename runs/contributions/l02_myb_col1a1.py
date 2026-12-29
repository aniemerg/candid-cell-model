"""PMID 9989795, human fibroblast alpha1(I) reporter activation.
Resolve the response separately from COL1A2 since promoter binding
evidence there does not establish direct c-MYB occupancy here.
Select translation-ready transcripts after implicit processing.
Do not also supply the same molecules to TENT5A.

With both promoter pulses present vary alpha1-responsive weight
at fixed c-MYB. Compare LARP6 access to alpha2 messages and P4HA
substrate delivery. One completed set needs two alpha1 chains and
one alpha2. Neither template nor regulator is consumed by output.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, parameter, reads_amount
from runs.contributions.l02_myb_col1a2 import ac, tx, myb
from runs.contributions.l04_tent5a import first
from runs.nuclear_inventory import cell, nucleus


class AlphaOneResponse(Component):
    source = (
        "Assume half response at 1 U available c-MYB and a twofold "
        "ceiling as for COL1A2. Restrict this pulse to 0.0005 U "
        "accessible template weight from background Pol II."
    )
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    _weight = template * (1 + factor / (half + factor))
    transcribe = flow(source=external("implicit_nucleotides"), target=message,
                      rate=ac.elongation.turnover * productive * _weight / (actb + aldh2 + 1 * U),
                      publish_total=True)


site = cell.stock(nucleus, "col1a1_responsive_template", U)
parts: tuple[Component, ...] = (
    AlphaOneResponse(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     factor=myb, template=site, message=first[1]),
)
start: dict[Stock, Quantity] = {site: 0 * U}
