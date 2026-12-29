"""A PTPRR encounter partitions ERK5 away from nascent FOS.

OPM-Q15256-Q13164. PMID 12042304 supports PTP-SL interaction
and suppression of ERK5. Choose the existing cytosolic KIM-competent
PTPRR proxy, excluding the PKA-blocked state. Interpret active ERK5
as doubly phosphorylated at the activation loop. Remove tyrosine
phosphate only, retaining threonine. Assume negligible activity of
this single-mark intermediate. Omit reciprocal PTPRR phosphorylation.

At fixed ERK5 and FOS inputs, vary soluble PTPRR and follow UBR1
commitment and ERK2 availability for import. Each complex retains
one phosphatase and one dual-marked kinase. Release one Pi only
on catalysis. Include free losses in total kinase accounting.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_ptprr import enzyme, phosphate_c
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_fos_erk5 import kinase
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ErkFiveDock(BAF45Binding):
    source = "Assume 1/(U T) association, 0.5/T escape. With turnover this gives 1 U apparent Km."


class ErkFiveReset(Component):
    source = "Borrow PTPRR-ERK2 0.5/T turnover after docking. Buffer water."
    held: Stock = reads_amount(U)
    ptp: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(0.5 / T, nonnegative=True)
    reset = cycle(rate=k * held, per_cycle=[
        spend(1, held), form(1, ptp), form(1, single), form(1, pi),
    ], publish_extent=True)


held = cell.stock(cytosol, "ptprr_dual_erk5", U)
single = cell.stock(cytosol, "thr_only_erk5", U)
parts: tuple[Component, ...] = (
    ErkFiveDock(scaffold=enzyme, partner=kinase, assembled=held),
    ErkFiveReset(held=held, ptp=enzyme, single=single, pi=phosphate_c),
    RemodelerAccess(pool=kinase).named("active_erk5_access"),
    RemodelerAccess(pool=held).named("ptprr_erk5_access"),
    degradation(single, 0.1 / T, source="Match free dual-marked kinase loss."),
)
start: dict[Stock, Quantity] = {held: 0 * U, single: 0 * U}
