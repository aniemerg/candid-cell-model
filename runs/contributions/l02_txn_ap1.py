"""P10599. Couple cytosolic thioredoxin renewal to nuclear AP-1 access.

PMID 11118054 HeLa and Jurkat observations support TXN translocation
and Ref-1 association. PMID 1537340 supports Ref-1-dependent redox
activation of Jun/Fos DNA binding. Assume a selected nuclear c-Jun
cohort carries a reversible two-electron oxidation blocking competence.
After reduction expose it to both COP1 and Fra-1 assembly. Transfer of
DNA-binding competence to this partner context and the coarse-grained
electron relay are hypotheses. Do not modify promoter specificity or
infer Ref-1 occupancy on DNA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import oxidized, reduced
from runs.contributions.l09_cop1 import client
from runs.nuclear_inventory import cell, nucleus


class NuclearRedoxRelay(Component):
    source = (
        "Compare optional 0.5/T entry against off, 2 T return. "
        "Borrow TXNRD1 1 T unit encounter scale for both exchanges. "
        "Count effective redox equivalents without assigning an "
        "APEX1 disulfide or resolving short-lived intermediates. "
        "Closed TXN and Ref-1 over pulse, proton exchange buffered."
    )
    cyt_red: Stock = reads_amount(U)
    cyt_ox: Stock = reads_amount(U)
    nuc_red: Stock = reads_amount(U)
    nuc_ox: Stock = reads_amount(U)
    ref_ox: Stock = reads_amount(U)
    ref_red: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    entry = parameter(0 / T, nonnegative=True)
    export = parameter(0.5 / T, nonnegative=True)
    recharge = parameter(1 / (U * T), nonnegative=True)
    reduction = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=cyt_red, target=nuc_red, rate=entry * cyt_red)
    leave = flow(source=nuc_ox, target=cyt_ox, rate=export * nuc_ox)
    reset = cycle(rate=recharge * nuc_red * ref_ox,
                  per_cycle=[move(1, nuc_red, nuc_ox), move(1, ref_ox, ref_red)])
    enable = cycle(rate=reduction * ref_red * waiting,
                   per_cycle=[move(1, ref_red, ref_ox), move(1, waiting, ready)], publish_extent=True)


nuc_red, nuc_ox, ref_ox, ref_red, waiting = states = tuple(cell.stock(nucleus, name, U) for name in (
    "reduced_txn1", "oxidized_txn1", "ref1_pending_reduction", "ref1_redox_ready", "c_jun_oxidized",
))
parts: tuple[Component, ...] = (
    NuclearRedoxRelay(cyt_red=reduced, cyt_ox=oxidized, nuc_red=nuc_red, nuc_ox=nuc_ox,
                      ref_ox=ref_ox, ref_red=ref_red, waiting=waiting, ready=client),
)
# At fixed waiting, Ref-1 and Fra-1 inputs compare NOTCH4 occupancy
# and cytosolic ADP reduction. Include both nuclear forms in TXN totals
# and waiting in c-Jun totals before activation.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
