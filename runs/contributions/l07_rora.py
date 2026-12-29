"""R-HSA-9922984, Sato et al. 2004, mouse SCN inference.

Normal Rora expression depends on Clock. Resolve the dependent fraction
in a permissive clock context without inferring direct DNA binding or a
human phase. Use 0.001 U available RORA template weight as for DBP in
that context. Outside it no additional expression is assigned.

Reuse nuclear RORA. With cofactor sets available the product can enter
ARNTL activation, otherwise it can compete for CPT1A and SREBF1. Count
one receptor in each occupied state and retire free protein only.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l07_clock as c, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_srebf1 import rora
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class RoraResponse(MNTTemplate):
    source = "R-HSA-9922984. Borrow 1 U CLOCK half-response from the PER family."
    activator: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.0001, 1000))
    transcribe = flow(
        source=external("implicit_nucleotides"), target=MNTTemplate.message,
        rate=ac.elongation.turnover * MNTTemplate.productive * MNTTemplate.available
        / (MNTTemplate.actb + MNTTemplate.aldh2 + 1 * U) * activator / (activator + half),
        publish_total=True,
    )


template = cell.stock(nucleus, "clock_responsive_rora_template", U)
message = cell.stock(cytosol, "rora_mrna", U)
inactive = cell.stock(cytosol, "inactive_rora_mrna", U)
engaged = cell.stock(cytosol, "rora_ribosomes", U)
parts: tuple[Component, ...] = (
    RoraResponse(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 activator=c.clock_bmal1, available=template, message=message).named("rora_roraresponse"),
    tr.MessageDecay(message=message, inactive=inactive).named("rora_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=rora).named("translate_rora"),
    degradation(rora, 0.25 / T, source="Assume rapid nuclear entry and 4 T lifetime as for RORγ1."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (template, message, inactive, engaged)}
