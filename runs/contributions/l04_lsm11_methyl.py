"""PMC10578488. Recombinant Lsm10/11 associates with the
cytoplasmic methylosome via PRMT5. WDR77 is a resident subunit.
Model a selected methylated cohort with one transfer on each of
two LSM11 arginines as a minimum. Additional transfers and SmE
methylation unresolved. No universal requirement for modification.
Supply separate cytosolic U7 RNA and LSM10/11 pairs instead of
preassembled subcores. Vary shared methylosome at matched trimer
and SmD3-B for U7 closure, histone cleavage and U1 assembly.
Count one enzyme equivalent per occupied pair, two SAH per release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_prmt5 as writer, l04_snrpd3 as u7, l06_snrpf as sm
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HistoneSmPreparation(Component):
    source = (
        "Assume 1 T unit capture, two serial 0.25/T transfers at unit "
        "SAM as for SmD3, and 1 T unit assembly with SMN permissive."
    )
    pair: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    efg: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    subcore: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(0.125 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * pair * enzyme, per_cycle=[move(1, pair, held), spend(1, enzyme)])
    methylate = cycle(rate=transfer * held * sam,
                      per_cycle=[move(1, held, marked), move(2, sam, sah), form(1, enzyme)])
    assemble = cycle(rate=loading * marked * efg * rna,
                     per_cycle=[move(1, rna, subcore), spend(1, marked), spend(1, efg)],
                     publish_extent=True)


pair, held, marked, rna = (
    cell.stock(cytosol, key, U) for key in
    ("lsm10_lsm11", "methylosome_lsm10_lsm11", "lsm10_methyl_lsm11", "u7_cytosolic_rna")
)
parts: tuple[Component, ...] = (
    HistoneSmPreparation(pair=pair, enzyme=writer.enzyme, held=held, marked=marked,
                         sam=writer.pool.sam, sah=writer.pool.sah, efg=sm.trimer, rna=rna, subcore=u7.subcore),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, held, marked, rna)}
