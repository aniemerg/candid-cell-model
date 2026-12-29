"""Track checkpoint marking of existing CMG in an optional cycling cohort.

R03 Q9NY74 IDA 721797 identifies ATR as the kinase. PMID 30139873
motivates an RPA-associated activation step, represented by prelocalized
ETAA1. PMID 15210935 supports human MCM2 phosphorylation by ATR. Assume
that MCM2 within the tracked CMG population is accessible to this route.
ETAA1 specificity of this marking is a hypothesis. No damage, repair,
arrest, or speed response is inferred. Compare equal CMG input pulses with
different available ETAA1. Sum unmarked and marked CMG for fork totals.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l10_cmg as cmg
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.nuclear_inventory import cell, nucleus


class CheckpointMark(Component):
    source = (
        "Assume one prelocalized ETAA1 per activated ATR-ATRIP, reversible "
        "with 2 T mean residence. Pool unmodeled activation factors. Track "
        "one phosphate per MCM2, no erasure within the pulse. Unit inputs "
        "give a 1 T activation and marking timescale, both synthetic."
    )
    available: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    associate = cycle(
        rate=binding * available * activator,
        per_cycle=[spend(1, available), spend(1, activator), form(1, kinase)],
    )
    dissociate = cycle(
        rate=release * kinase,
        per_cycle=[spend(1, kinase), form(1, activator), form(1, available)],
    )
    label_fork = cycle(
        rate=activity * kinase * substrate * atp,
        per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True,
    )


atr = cell.stock(nucleus, "available_atr_atrip", U)
etaa1 = cell.stock(nucleus, "localized_etaa1", U)
active = cell.stock(nucleus, "etaa1_active_atr_atrip", U)
checkpoint = CheckpointMark(
    available=atr, activator=etaa1, kinase=active, substrate=cmg.active,
    product=cmg.marked, atp=atp_c, adp=adp_c,
)
parts: tuple[Component, ...] = (checkpoint,)
# Closed mature protein sets over one short pulse, no synthesis or loss.
# No ETAA1 recruitment selected by default. Available ATR amount synthetic.
start: dict[Stock, Quantity] = {atr: 1 * U, etaa1: 0 * U, active: 0 * U}
