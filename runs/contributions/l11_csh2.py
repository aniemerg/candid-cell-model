"""Compare PRL-dependent pit use and ZIP4 entry with equal zinc,
PRL and PRLR across placental lactogen inputs. Count one zinc and
one hormone in each bound state, two receptors in the final one.
Follow initial competition only, before placental ligand clearance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_zip4 import outside
from runs.contributions.l12_prl import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LactogenCapture(Component):
    source = (
        "P0DML3 pregnancy-associated extracellular mature hPL pulse. "
        "PMID 2040614 tight human PRLR ectodomain binding requires zinc, "
        "much weaker growth hormone receptor binding than hGH. Limit "
        "to surface PRLR with one bridging zinc at first engagement. "
        "Borrow PRL second-site recruitment and unit binding scales "
        "at 1 U zinc. Assume 2 T dwell at either step, omit weak "
        "zinc-free binding and mixed soluble complexes."
    )
    hormone: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    initial = parameter(1 / (U * U * T), nonnegative=True)
    recruit = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=initial * hormone * receptor * zinc,
                 per_cycle=[move(1, hormone, single), spend(1, receptor), spend(1, zinc)])
    leave = cycle(rate=release * single,
                  per_cycle=[move(1, single, hormone), form(1, receptor), form(1, zinc)])
    pair = cycle(rate=recruit * single * receptor,
                 per_cycle=[move(1, single, paired), spend(1, receptor)], publish_extent=True)
    split = cycle(rate=release * paired, per_cycle=[move(1, paired, single), form(1, receptor)])


hpl = cell.stock(cytosol, "outside_placental_lactogen", U)
single = cell.stock(cytosol, "hpl_zinc_prlr", U)
paired = cell.stock(cytosol, "hpl_zinc_two_prlr", U)
parts: tuple[Component, ...] = (
    LactogenCapture(hormone=hpl, zinc=outside, receptor=receptor, single=single, paired=paired),
    Access(pool=single).named("hpl_single_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (hpl, single, paired)}
