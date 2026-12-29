"""O95433 PMID 29127155. Tyr223-phosphorylated AHA1 can displace
TSC1 from HSP90. Test a limiting case in which displacement during
either TSC2 pass releases the unfinished client for retry. Preserve
any earlier folded TSC2. No inference of failed folding or degradation.

Use an optional premarked AHA1 pulse separate from basal cochaperones.
Retain its mark over the short comparison. No inferred kinase input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l02_tsc1 as tsc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AhaDisplacement(Component):
    source = (
        "Assume 1/(U T) exchange at one AHA1 per HSP90 dimer and "
        "2/T access to occupied complexes, shared with TSC2 release."
    )
    helper: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    switched: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(occupied, capacity=limit * occupied, grant=proportional)
    replace = cycle(rate=exchange * helper * occupied,
                    per_cycle=[move(1, occupied, switched), spend(1, helper),
                               form(1, scaffold), form(1, client)], publish_extent=True)


class AhaStimulation(Component):
    source = (
        "PMID 12504007 supports ATPase stimulation. Assume twice "
        "the CDC37 pass rate, one effective ATP and rapid reopening. "
        "Allow direct binding as well as exchange."
    )
    helper: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(helper, capacity=limit * helper, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * helper * free, per_cycle=[move(1, free, held), spend(1, helper)])
    reopen = cycle(rate=turnover * held * atp,
                   per_cycle=[move(1, held, free), form(1, helper), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)


helper = cell.stock(cytosol, "aha1_py223", U)
held = cell.stock(cytosol, "hsp90_dimer_aha1_py223", U)
parts: tuple[Component, ...] = (
    AhaStimulation(helper=helper, free=tsc.empty, held=held,
                   atp=tsc.atp_c, adp=tsc.adp_c, pi=tsc.phosphate_c),
    *(AhaDisplacement(helper=helper, occupied=occupied, switched=held,
                       scaffold=scaffold, client=tsc.client).named(label)
      for occupied, scaffold, label in ((tsc.first, tsc.pair, "aha_first"),
                                        (tsc.second, tsc.partial, "aha_second"))),
)
# At matched HSP90 vary premarked helper. Compare completed GAP
# and RHEB-GTP. Helper plus held is fixed. Held counts two HSP90AA1.
start: dict[Stock, Quantity] = {helper: 0 * U, held: 0 * U}
