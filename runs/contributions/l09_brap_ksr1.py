"""BRAP holds KSR1 until it ubiquitinates itself and lets go.

R-HSA-5674022 (Reactome release 99, Negative regulation of the MAPK
pathway): BRAP autoubiquitinates, citing PMID 19091743, PMID 18332145 and
PMID 14724641. In that work the RING protein, also called IMP, binds the
KSR1 scaffold and keeps it out of the MAPK module, and Ras-triggered
autoubiquitination releases the scaffold.

l11_ksr1 shares free KSR1 between its MEK1 partner role and the MEK2 relay
of l07_ksr1_mek2, with nothing withdrawing it. Add the brake: a BRAP cohort
binds free KSR1, and a charged UBE2D package of l09_uba1 lets the ligase
tag itself, which releases the scaffold and leaves ubiquitinated BRAP; a
slow lumped removal returns it to the free pool with its ubiquitin going
back to the free pool of l09_uba6.

So BRAP amount now sets how much scaffold the MEK1 and MEK2 routes see, the
release costs one charged E2, and the ubiquitin returns rather than
accumulating. BRAP starts at zero, so the default cell is unchanged.

Ras does not gate the self-tagging here: the Ras-GTP that triggers it in the
cited work is not read, so the rate stands for a permissive state rather
than the switch itself. Whether tagged BRAP is degraded is not resolved; the
limiting case here is that it is reused. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l11_ksr1 import ksr1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ScaffoldHold(Component):
    source = (
        "R-HSA-5674022 with PMIDs 19091743, 18332145 and 14724641 for the "
        "contact, the self-tagging and the release. No rate is reported. "
        "Assume one BRAP per scaffold with the 1/(U T) association of "
        "l11_ksr1 and a 10 T hold, longer than its 1/T MEK release, so the "
        "brake lasts. Borrow 1/(U T) for the transfer from the other "
        "self-tagging routes of this cell and a slow 0.1/T removal of the "
        "mark, since no deubiquitinase is named. One ubiquitin stands for "
        "the chain."
    )
    brap: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    removal = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=binding * brap * scaffold,
                 per_cycle=[move(1, brap, held), spend(1, scaffold)], publish_extent=True)
    let_go = cycle(rate=off * held, per_cycle=[move(1, held, brap), form(1, scaffold)])
    self_tag = cycle(rate=transfer * held * donor,
                     per_cycle=[move(1, held, marked), move(1, donor, discharged),
                                form(1, scaffold)], publish_extent=True)
    erase = cycle(rate=removal * marked,
                  per_cycle=[move(1, marked, brap), form(1, ub)], publish_extent=True)


brap = cell.stock(cytosol, "available_brap", U)
held = cell.stock(cytosol, "brap_ksr1", U)
marked = cell.stock(cytosol, "ub_brap", U)
# Free KSR1 keeps its declaration, start and allocation policy in l11_ksr1,
# and the charged donor, the discharged E2 and free ubiquitin their own.
parts: tuple[Component, ...] = (
    ScaffoldHold(brap=brap, scaffold=ksr1, held=held, donor=charged, discharged=e2,
                 marked=marked, ub=ubiquitin).named("l09_brap_holds_ksr1"),
    *(Access(pool=s).named("l09_" + label + "_access")
      for s, label in ((brap, "available_brap"), (held, "brap_ksr1"), (marked, "ub_brap"))),
    synthesis(brap, 0 * U / T, source="Optional cytosolic BRAP cohort."),
    degradation(brap, 0.1 / T, source="Borrow the 10 T free lifetime of other cytosolic ligases here."),
)
# Each held unit counts one BRAP and one KSR1; the marked unit counts one
# BRAP with its ubiquitin and holds no scaffold.
start: dict[Stock, Quantity] = {brap: 0 * U, held: 0 * U, marked: 0 * U}
