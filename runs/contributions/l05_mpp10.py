"""O00566, PMID 12655004. Human IMP3 and IMP4 bind MPHOSPH10
in a stable trimer found with U3 in large particles. Use one nuclear
assembly pool including material delivered via UTP3. The same trimer
can serve an RPS5-associated cohort or enter an RRP36-dependent
particle here. Its allocation belongs to l06_mpp10_us7.

Replace an equal portion of l05_rrp36.waiting with the U3-bearing
precursor below. Compare RPS5 capture and subsequent A1 cleavage
as nuclear import varies. Count one of each subunit from assembly
through processome reuse. PMID 29449567 hepatocyte bulk hours
do not calibrate the free nuclear lifetime in T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_rrp36 import waiting
from runs.contributions.l06_mpp10 import mpp10, imp3, imp4, trimer
from runs.nuclear_inventory import cell, nucleus


class Mpp10Recruitment(Component):
    source = "Assume 1 T capture at 0.25 U trimer as for RRP36."
    trimer: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    recruitment = parameter(4 / (U * T), nonnegative=True)
    load = cycle(rate=recruitment * trimer * partial,
                 per_cycle=[move(1, partial, assembled), spend(1, trimer)], publish_extent=True)


partial = cell.stock(nucleus, "precursor_waiting_for_mpp10_rrp36", U)
parts: tuple[Component, ...] = (
    Mpp10Recruitment(trimer=trimer, partial=partial, assembled=waiting),
)
start: dict[Stock, Quantity] = {partial: 0 * U}
