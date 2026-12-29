"""O95073, PMID 20531236. X11alpha PDZ interaction and reporter
repression motivate an effective nuclear signal. The site of association
and direct promoter contact are unresolved. Represent signaling-competent
APBA1 separately from CASK-bound dendritic scaffolds. Count one APBA1
and one FSBP per signal and assume both persist during the pulse.

Compare at fixed accessible GSK3B template weight (e.g. 0.001 U as for
PPARG2) with APBA1 present and varying FSBP. Only the pair represses.
Assume rapid export and maturation into the existing soluble cohort.
Count new protein through free, bound, tagged and degraded equivalents.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_fbxo17 import client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class GskPromoter(Component):
    source = "Borrow background Pol II allocation and assume half repression at 0.1 U pair."
    signal: Stock = reads_amount(U)
    weight: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    inhibition = parameter(10 / U, nonnegative=True)
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=ac.elongation.turnover * productive * weight
                   / (1 * U + actb + aldh2) / (1 + inhibition * signal), publish_total=True)


factor, adapter, pair, template = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "fsbp", "signaling_apba1", "fsbp_apba1", "accessible_gsk3b",
))
message, inactive, busy = cyt = tuple(cell.stock(cytosol, key, U) for key in (
    "gsk3b_mrna", "gsk3b_inactive", "gsk3b_ribosomes",
))
parts: tuple[Component, ...] = (
    # Borrow cap-partner encounter and release for reversible 1:1 occupancy.
    CapPartner(cap=adapter, partner=factor, occupied=pair).named("fsbp_signal"),
    GskPromoter(signal=pair, weight=template, productive=ac.productive,
                actb=tx.actb_available, aldh2=tx.aldh2_available, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("gsk3b_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=client).named("gsk3b_translation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
