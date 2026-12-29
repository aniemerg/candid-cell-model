"""R-HSA-9837179, PMID 25683715 report binding to human 12S
and mitochondrial messages. doi:10.1093/nar/gkaf665 supports
endonucleolytic processing of noncanonical mRNA junctions. Assume
ATP8/ATP6–CO3 RNA is already processed at the distal CO3 end with
its short tail. Cutting the junction creates two RNA bodies, leaving
the upstream message bicistronic. No cleavage of 12S inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_fastkd2 import GranuleAccess
from runs.contributions.l03_mtpap import short
from runs.contributions.l03_nsun4 import unmarked
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JunctionProcessing(Component):
    source = (
        "Allow reversible binding of an accessible unmarked 12S particle "
        "before NSUN4. Assume exclusive granule occupancy and one FASTKD5 "
        "per RNA. Borrow FASTKD2 unit-input capture, release and processing "
        "times of 1 T. Buffer water and protect bound factor from loss."
    )
    enzyme: Stock = reads_amount(U)
    ribosomal: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    upstream: Stock = reads_amount(U)
    downstream: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * enzyme * ribosomal,
                 per_cycle=[spend(1, enzyme), spend(1, ribosomal), form(1, occupied)])
    leave = cycle(rate=release * occupied,
                  per_cycle=[spend(1, occupied), form(1, enzyme), form(1, ribosomal)])
    engage = cycle(rate=association * enzyme * precursor,
                   per_cycle=[spend(1, enzyme), spend(1, precursor), form(1, engaged)])
    cut = cycle(rate=processing * engaged,
                per_cycle=[spend(1, engaged), form(1, enzyme), form(1, upstream), form(1, downstream)],
                publish_extent=True)


factor, occupied, precursor, engaged, upstream = (
    cell.stock(matrix, name, U) for name in (
        "free_fastkd5", "fastkd5_12s", "mt_atp8_atp6_co3_short_tail",
        "fastkd5_atp6_co3_junction", "released_mt_atp8_atp6",
    )
)
route = JunctionProcessing(enzyme=factor, ribosomal=unmarked, occupied=occupied,
                           precursor=precursor, engaged=engaged, upstream=upstream, downstream=short)
parts: tuple[Component, ...] = (
    route,
    GranuleAccess(factor=factor).named("fastkd5_access"),
    GranuleAccess(factor=unmarked).named("pre_ssu_fastkd5_nsun4_access"),
    synthesis(factor, 0.05 * U / T, source="Balance unit active FASTKD5 pool."),
    degradation(factor, 0.05 / T, source="Borrow FASTKD2 free lifetime of 20 T."),
)
# At fixed junction input add 12S to delay MTPAP substrate production.
# Precursor + engaged + upstream counts every initial ATP6 body.
start: dict[Stock, Quantity] = {
    factor: 1 * U, occupied: 0 * U, precursor: 0 * U, engaged: 0 * U, upstream: 0 * U,
}
