"""PMID 24185704, in vitro insulin receptor splicing. Downstream
MBNL1 binding enhances upstream U2AF65 association and exon 11
inclusion. Model competition with hnRNP H and CELF1 (PMID 16946708)
via the same INSR precursor. No direct protein antagonism required.
Interpret the existing U2AF pool as competent heterodimer. Preserve
the basal and MBNL2 contributions for other routes.

Compare matched nuclear hnRNP H and CELF1 with increasing MBNL1
for the long template and free U2AF available for ACTB. Count one
precursor, MBNL1 and U2AF per committed intermediate. Fold removal
of flanking introns and export into release as in the skipping arm.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_mbnl1 as muscle, l04_mbnl2 as insr, l04_u2af as af
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class InsrInclusion(Component):
    source = "Match cooperative skipping at 1 T capture with unit partners and 1 T resolution."
    precursor: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    auxiliary: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=capture * precursor * factor * auxiliary,
                   per_cycle=[move(1, precursor, bound), spend(1, factor), spend(1, auxiliary)])
    include = cycle(rate=processing * bound,
                    per_cycle=[move(1, bound, long), form(1, factor), form(1, auxiliary)], publish_extent=True)


bound = cell.stock(nucleus, "insr_mbnl1_u2af", U)
parts: tuple[Component, ...] = (
    Access(pool=muscle.mbnl).named("mbnl1_exon_access"),
    InsrInclusion(precursor=insr.pre, factor=muscle.mbnl, auxiliary=af.free_u2af, bound=bound, long=insr.long),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
