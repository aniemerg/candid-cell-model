"""Compare dUMP conversion at matched serine input with altered MTHFR supply.

Each reduced folate retains one carbon. The alternative transfers it into
dTMP, leaving DHF. Include both products of folate processing alongside
THF and methylene-THF for folate balance. No DHF recycling in this window.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_shmt1 import methylene
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class FolatePartition(Component):
    source = (
        "P42898 row 269043 IDA, PMID 29891918 human MTHFR. Model active "
        "FAD-bound equivalents under fixed SAM inhibition, without treating "
        "nuclear SAM as a cytosolic concentration. UniProt P04818 TYMS "
        "EC 2.1.1.45. Assume cytosolic substrate competition outside nuclear "
        "replication assemblies. Illustrative equal 1/T hazards at unit "
        "inputs. Share up to 3/T across these routes and reverse SHMT1."
    )
    reductase: Stock = reads_amount(U)
    synthase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    dhf: Stock = reads_amount(U)
    dump: Stock = reads_amount(U)
    dtmp: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(donor, capacity=ceiling * donor, grant=proportional)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    methylation = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(
        rate=reduction * reductase * donor * reduced,
        per_cycle=[spend(1, donor), spend(1, reduced), form(1, methyl), form(1, oxidized)],
        publish_extent=True,
    )
    transfer = cycle(
        rate=methylation * synthase * donor * dump,
        per_cycle=[spend(1, donor), spend(1, dump), form(1, dhf), form(1, dtmp)],
        publish_extent=True,
    )


mthfr = cell.stock(cytosol, "active_mthfr", U)
tyms = cell.stock(cytosol, "active_tyms", U)
methyl = cell.stock(cytosol, "methyl_thf", U)
dhf = cell.stock(cytosol, "dihydrofolate", U)
dump = cell.stock(cytosol, "dump", U)
dtmp = cell.stock(cytosol, "dtmp", U)
partition = FolatePartition(reductase=mthfr, synthase=tyms, donor=methylene,
                            reduced=nadph, oxidized=nadp, methyl=methyl, dhf=dhf, dump=dump, dtmp=dtmp)
parts: tuple[Component, ...] = (
    partition,
    *(rule for catalyst in (mthfr, tyms) for rule in (
        synthesis(catalyst, 0.05 * U / T, source="Assume active supply balancing 1 U."),
        degradation(catalyst, 0.05 / T, source="Assume slow retirement over 20 T."),
    )),
)
# Synthetic dUMP matched to starting THF. Supply NADPH through shared redox.
start: dict[Stock, Quantity] = {mthfr: 1 * U, tyms: 1 * U, methyl: 0 * U, dhf: 0 * U, dump: 1 * U, dtmp: 0 * U}
