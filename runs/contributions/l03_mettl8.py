"""R03 Q9H825 rows 688792-3 and 688795-7. In human HEK293 cells
lacking METTL8, mt-tRNA(Thr) remained nearly fully aminoacylated
(https://doi.org/10.1038/s41467-021-27905-1). Give both forms equal
TARS2 charging rates. Test a modest assumed decoding penalty only.
Resolve Thr, leaving the Ser(UCN) target outside this pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_ears2 import extended
from runs.contributions.l03_mrps10 import small
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThrMethylation(Component):
    source = "Q9H825 GO:0052735. Assume free tRNA substrate and 1 T modification time at unit pools."
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(bare, capacity=limit * bare, grant=proportional)
    methylate = cycle(rate=activity * enzyme * bare * sam,
                      per_cycle=[spend(1, bare), spend(1, sam), form(1, modified), form(1, sah)],
                      publish_extent=True)


class ThrElongation(Component):
    source = (
        "Borrow matrix RARS2 charging and elongation scales with buffered GTP. "
        "Hypothetical demand after the EARS2 step. Use 80 percent relative "
        "decoding without m3C32 as sensitivity assumption, no absolute block."
    )
    ligase: Stock = reads_amount(U)
    thr: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    monophosphate: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    ribosomes: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * U * T), nonnegative=True)
    decode = parameter(1 / (U * U * T), nonnegative=True)
    relative = parameter(0.8, nonnegative=True)
    _charge = activity * ligase * thr * atp
    _extend = decode * ribosomes * peptide
    load_bare = cycle(rate=_charge * bare,
        per_cycle=[spend(1, thr), spend(1, atp), spend(1, bare), form(1, first),
                   form(1, monophosphate), form(1, diphosphate)])
    load_modified = cycle(rate=_charge * modified,
        per_cycle=[spend(1, thr), spend(1, atp), spend(1, modified), form(1, second),
                   form(1, monophosphate), form(1, diphosphate)])
    slow = cycle(rate=_extend * first * relative,
        per_cycle=[spend(1, first), spend(1, peptide), form(1, bare), form(1, product)],
        publish_extent=True)
    fast = cycle(rate=_extend * second,
        per_cycle=[spend(1, second), spend(1, peptide), form(1, modified), form(1, product)],
        publish_extent=True)


active = cell.stock(matrix, "active_mettl8", U)
tars = cell.stock(matrix, "active_tars2", U)
sam = cell.stock(matrix, "sam", U)
sah = cell.stock(matrix, "sah", U)
bare = cell.stock(matrix, "trna_thr", U)
modified = cell.stock(matrix, "trna_thr_m3c", U)
first = cell.stock(matrix, "thr_trna_thr", U)
second = cell.stock(matrix, "thr_trna_thr_m3c", U)
thr = cell.stock(matrix, "threonine", U)
product = cell.stock(matrix, "thr_extended_peptide", U)
writer = ThrMethylation(enzyme=active, bare=bare, modified=modified, sam=sam, sah=sah)
extension = ThrElongation(ligase=tars, thr=thr, atp=atp_m, monophosphate=amp, diphosphate=ppi,
                          bare=bare, modified=modified, first=first, second=second,
                          ribosomes=small, peptide=extended, product=product)
parts: tuple[Component, ...] = (writer, extension, *(
    part for enzyme in (active, tars) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced matrix import."),
        degradation(enzyme, 0.05 / T, source="Borrow illustrative RARS2 20 T lifetime."),
    )
))
# Unit immature cohort with matched SAM. Supply a Thr pulse for charging.
start: dict[Stock, Quantity] = {
    active: 1 * U, tars: 1 * U, sam: 1 * U, sah: 0 * U, bare: 1 * U, modified: 0 * U,
    first: 0 * U, second: 0 * U, thr: 0 * U, product: 0 * U,
}
