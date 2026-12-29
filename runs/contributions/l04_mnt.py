"""Negative feedback from MNT-MAX occupancy to shared translation demand.

CPX-2518 Description and physical interaction support a repressor. The
(0) counts are unresolved. Assume one partner each. Promoter occupancy
and reporter experiments in MAX-deficient and restored cell systems
(PMC7029127) motivate MNT autorepression. Track only the MAX-dependent
route. Ignore MAX-independent repression and other dimer partners here.

Reserve up to 0.01 U of transcription's 1 U background locus weight for
MNT. Occupied sites cede that share to untracked genes. Fold processing
and export into template arrival and rapid nuclear localization into
translation completion. Use standard shared ribosome loading and template
loss. Choose binding/exchange on the 1 T initiation scale. Only free MNT
turns over, on a slower 10 T scale. All amounts and rates hypothetical.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, proportional, reads_amount, share, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class MNTRepression(Component):
    source = "CPX-2518. Resolve heterodimer formation and promoter binding separately."
    factor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    open_site: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    turnover_access = share(factor, capacity=ceiling * factor, grant=proportional)
    access = share(dimer, capacity=ceiling * dimer, grant=proportional)
    join = cycle(
        rate=association * factor * partner,
        per_cycle=[spend(1, factor), spend(1, partner), form(1, dimer)],
    )
    split = cycle(
        rate=release * dimer,
        per_cycle=[spend(1, dimer), form(1, partner), form(1, factor)],
    )
    bind = cycle(
        rate=association * dimer * open_site,
        per_cycle=[spend(1, dimer), spend(1, open_site), form(1, blocked)],
    )
    leave = cycle(
        rate=release * blocked,
        per_cycle=[spend(1, blocked), form(1, dimer), form(1, open_site)],
    )


class MNTTemplate(Component):
    source = "PMC7029127. Free promoter fraction controls a small Pol II completion share."
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=message,
        rate=ac.elongation.turnover * productive * available / (actb + aldh2 + 1 * U),
        publish_total=True,
    )


mnt = cell.stock(nucleus, "free_mnt", U)
max_free = cell.stock(nucleus, "free_max", U)
dimer = cell.stock(nucleus, "mnt_max", U)
available = cell.stock(nucleus, "available_mnt_promoter", U)
blocked = cell.stock(nucleus, "repressed_mnt_promoter", U)
message = cell.stock(cytosol, "mnt_mrna", U)
inactive = cell.stock(cytosol, "inactive_mnt_mrna", U)
engaged = cell.stock(cytosol, "mnt_ribosomes", U)
repressor = MNTRepression(factor=mnt, partner=max_free, dimer=dimer, open_site=available, blocked=blocked)
template = MNTTemplate(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=available, message=message,
)
parts: tuple[Component, ...] = (
    repressor, template,
    tr.MessageDecay(message=message, inactive=inactive).named("mnt_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=mnt).named("mnt_translation"),
    degradation(mnt, 0.1 / T, source="Assume slow turnover of unbound MNT."),
)
start: dict[Stock, Quantity] = {
    mnt: 0.5 * U, max_free: 0.5 * U, dimer: 0 * U, available: 0.01 * U, blocked: 0 * U,
    message: 0 * U, inactive: 0 * U, engaged: 0 * U,
}
