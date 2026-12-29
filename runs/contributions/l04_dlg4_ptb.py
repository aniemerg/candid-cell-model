"""PMID 22246437, mouse embryonic brain. Apply repression of
DLG4 exon 18 by either PTB paralog to an optional human neuronal
precursor. Leave developmental expression changes to input pools.
Assume the two factors compete and that skipping creates an NMD
substrate after initial termination. Use the existing FXR2 pathway
for included messages. No new protein supply outside translation.

At matched SRRM4 and DLG4 precursor vary PTBP2 precursor and follow
UPF1 occupancy, PTBP2 available to SRC and DLG4 ribosome loading.
Count one PTB per held RNA until skipping. Track one RNA through
either TAP complex and through delivery into surveillance or the
free and FXR2-bound coding template pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l04_luc7l3 as choice, l04_srrm4 as neural, l05_fxr2 as distal
from runs.contributions.l12_raver2 import ptb
from runs.nuclear_inventory import cell, nucleus


class ExonEighteen(Component):
    source = "Assume 1 T basal inclusion and equal 1 T unit PTB commitments as for LUC7."
    precursor: Stock = reads_amount(U)
    coding: Stock = reads_amount(U)
    processing = parameter(1 / T, nonnegative=True)
    include = flow(source=precursor, target=coding, rate=processing * precursor)


precursor, first, second, included, skipped, full, short = states = tuple(
    cell.stock(nucleus, "dlg4_" + name, U) for name in (
        "precursor", "ptbp1", "ptbp2", "ex18", "skip18", "tap_ex18", "tap_skip18",
    )
)
parts: tuple[Component, ...] = (
    choice.Access(pool=precursor).named("dlg4_ptb_access"),
    ExonEighteen(precursor=precursor, coding=included),
    choice.LucChoice(factor=ptb, precursor=precursor, held=first, product=skipped).named("dlg4_ptbp1"),
    choice.LucChoice(factor=neural.ptbp2, precursor=precursor, held=second, product=skipped).named("dlg4_ptbp2"),
    choice.export.HostDelivery(nuclear=included, receptor=choice.export.tap.pair,
                               loaded=full, message=distal.message).named("dlg4_ex18_export"),
    choice.export.HostDelivery(nuclear=skipped, receptor=choice.export.tap.pair,
                               loaded=short, message=choice.nmd.qualifying).named("dlg4_nmd_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
