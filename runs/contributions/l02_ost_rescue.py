"""R-HSA-446209. A short, accessible first lumenal loop can be rescued.

PMC6683751 glycoproteomics supports STT3B-sensitive sites on short
loops of multispanning proteins. Use a conditional subset of the
OST-A exit in l06_osta. The post-insertion timing is an assumption.
Exclude terminal-tail extrapolation. Reuse assembled OST-B as one
catalytic unit, without requiring both MAGT1 and TUSC3.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_ost import ost, donor, carrier
from runs.contributions.l06_osta import unmodified, modified
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SkippedLoopTransfer(Component):
    source = (
        "At unit OST-B assume 1 T encounter and 1 T loss of access "
        "as in l02_cdh1_ost. Allow reversible occupancy while waiting "
        "for mature ER LLO, matching unit transfer to 1 T dissociation. "
        "Use zero capture for an acceptor-free control. No further "
        "trimming or degradation inferred from occupancy alone."
    )
    skipped: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    expiry = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(skipped, capacity=limit * skipped, grant=proportional)
    held_access = share(held, capacity=limit * held, grant=proportional)
    recruit = cycle(rate=capture * skipped * enzyme,
                    per_cycle=[move(1, skipped, held), spend(1, enzyme)])
    detach = cycle(rate=off * held, per_cycle=[move(1, held, skipped), form(1, enzyme)])
    miss = flow(source=skipped, target=closed, rate=expiry * skipped)
    rescue = cycle(rate=transfer * held * lipid,
                   per_cycle=[move(1, held, product), move(1, lipid, carrier),
                              form(1, enzyme)], publish_extent=True)


held = cell.stock(cytosol, "er_ost_b_skipped_loop", U)
closed = cell.stock(cytosol, "er_untagged_loop_inaccessible", U)
route = SkippedLoopTransfer(skipped=unmodified, enzyme=ost, held=held, closed=closed,
                            lipid=donor, carrier=carrier, product=modified)
parts: tuple[Component, ...] = (route,)
# At matched OST-A exit and finite donor vary OST-B capture. Compare
# ERAD transfer and final tagged cargo. Count held in both cargo
# and OST-B totals. Each rescue consumes one LLO and releases Dol-PP.
start: dict[Stock, Quantity] = {held: 0 * U, closed: 0 * U}
