"""Q8TAG5, PMC5551894. Preadipocyte studies support intracellular
VSTM2A activity and BMP-dependent PPARgamma induction. Borrow
direction for a conditional human precursor cohort. Read BMP4
receptor occupancy and nuclear SMAD1/4 as joint signal proxies.
Only the VSTM2A-dependent increment is resolved, with no direct
promoter contact or secreted ligand action attributed to VSTM2A.
Assume PPARgamma2 product, rapid processing and protein delivery.

At equal receptor and precursor state compare ELOVL3 template
production and FBXO9 use across intracellular VSTM2A pulses.
Count one completed chain in mobile, promoter, conjugated or
retired states. No autonomous differentiation transition.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l02_crim1 import bound
from runs.contributions.l07_smad import heterotrimer
from runs.contributions.l09_fbxo9 import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PpargAmplification(Component):
    source = (
        "Assume up to 0.001 U background Pol II weight as for ELOVL3. "
        "Use 0.1 U response scales for each signal, without fitting cell data."
    )
    receptor: Stock = reads_amount(U)
    smad: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    weight = parameter(0.001 * U, nonnegative=True)
    _signal = receptor / (0.1 * U + receptor) * smad / (0.1 * U + smad)
    _effect = factor / (0.1 * U + factor)
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=ac.elongation.turnover * productive * weight * _signal * _effect
                   / (1 * U + actb + aldh2), publish_total=True)


factor, message, inactive, busy = states = tuple(cell.stock(cytosol, key, U) for key in (
    "intracellular_vstm2a", "pparg2_mrna", "pparg2_inactive", "pparg2_ribosomes",
))
parts: tuple[Component, ...] = (
    PpargAmplification(receptor=bound, smad=heterotrimer, factor=factor, productive=ac.productive,
                       actb=tx.actb_available, aldh2=tx.aldh2_available, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("pparg2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=mobile).named("pparg2_translation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
