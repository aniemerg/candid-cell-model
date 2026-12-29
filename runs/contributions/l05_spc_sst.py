"""Q9BY50, PMID 34388369. The l11_spcs2 assembly route
supplies the shared SPC pool. Compare SEC11C input at fixed
SPCS1/2/3 and no additional SEC11A. P61278 motivates an ER
prosomatostatin client without implying paralog specificity.

At equal targeted precursor vary available SPC and follow PC2
occupancy and SST-14 release. Count one Sec61 in each occupied
or committed unit, one SPC in committed and one signal left
per processed chain. Protect bound complex from idle turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_preprogip import active, site
from runs.contributions.l05_pcsk2_sst import er
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PrecursorProcessing(Component):
    source = (
        "Assume targeted input and Sec61 capture as for GIP. "
        "Resolve SPC occupancy at CDH1 1 U effective midpoint "
        "and 1/T turnover with equal escape and turnover. Lump "
        "folding with release. Water and redox environment buffered."
    )
    cargo: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    encounter = parameter(2 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    enter = cycle(rate=docking * cargo * channel,
                  per_cycle=[move(1, cargo, occupied), spend(1, channel)])
    bind = cycle(rate=encounter * occupied * enzyme,
                 per_cycle=[move(1, occupied, committed), spend(1, enzyme)])
    off = cycle(rate=escape * committed, per_cycle=[move(1, committed, occupied), form(1, enzyme)])
    cut = cycle(rate=activity * committed,
                per_cycle=[move(1, committed, processed), form(1, signal), form(1, channel),
                           form(1, enzyme)], publish_extent=True)


cargo, occupied, committed, signal = states = tuple(cell.stock(cytosol, name, U) for name in (
    "targeted_preprosst", "sec61_preprosst", "sec61_spc_preprosst", "er_sst_signal_peptide",
))
parts: tuple[Component, ...] = (
    PrecursorProcessing(cargo=cargo, channel=site, occupied=occupied, enzyme=active,
                        committed=committed, processed=er, signal=signal),
    Access(pool=active).named("free_er_spc_access"),
    Access(pool=committed).named("spc_preprosst_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
