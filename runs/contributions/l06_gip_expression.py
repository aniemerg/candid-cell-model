"""R-HSA-400500. Optional intestinal K-cell promoter weight.

PMID 18343025, mouse endocrine cell lines, supports GATA4 enhancement
of existing GIP expression. Extrapolate direction only. Use an already
specified lineage with basal competence including other regulators.
No inference of K-cell identity from GATA4. Borrow l04_mnt Pol II
weighting and rapid processing plus export. Reserve up to 0.01 U of
background for this locus. Translation product includes targeting,
leaving actual SEC61 capture and signal removal with l05_preprogip.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l05_preprogip import cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class KCellOutput(Component):
    source = (
        "Assume quarter basal output and rapid GATA4 equilibration "
        "with 1 U half response. Use ACTB and ALDH2 denominator for "
        "the background share of productive polymerase."
    )
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    basal = parameter(0.25, within=(0, 1))
    _weight = template * (basal + (1 - basal) * factor / (1 * U + factor))
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=ac.elongation.turnover * productive * _weight / (actb + aldh2 + 1 * U),
                   publish_total=True)


factor = cell.stock(nucleus, "active_gata4", U)
template = cell.stock(nucleus, "k_cell_gip_promoter", U)
message = cell.stock(cytosol, "gip_message", U)
inactive = cell.stock(cytosol, "inactive_gip_message", U)
engaged = cell.stock(cytosol, "preprogip_engaged", U)
parts: tuple[Component, ...] = (
    KCellOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                template=template, factor=factor, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("gip_message_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cargo).named("translate_preprogip"),
    synthesis(factor, 0 * U / T, source="Optional nuclear GATA4 input."),
    degradation(factor, 0.05 / T, source="Assume 20 T nuclear lifetime matching SRSF11."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, template, message, inactive, engaged)}
