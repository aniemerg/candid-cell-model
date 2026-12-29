"""R-HSA-9708292. PMID 19850906, human cell Dicer-dependent 5' tRNA
fragments and tRNA-Gln cleavage. Restrict to an accessible fraction
of cytosolic uncharged Gln tRNA. No general Dicer requirement for tRF
production assumed. Each bound unit withholds one carrier from QARS1
and PUS3 and one DICER1 from pre-let-7. Count one fragment plus its
remainder as a single retired carrier. No guide activity inferred.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_dicer as hairpin
from runs.contributions.l05_snat1 import trna
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlnFragmentation(Component):
    source = (
        "Borrow pre-let-7 binding at 1/(U T) and cleavage at 1/T, "
        "buffer water and metal. Set accessible fraction separately "
        "because tRNA folding and modification context are unresolved. "
        "Use existing Dicer and uncharged carrier allocations."
    )
    dicer: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    accessible = parameter(0, within=(0, 1))
    bind = cycle(rate=accessible * hairpin.processing.association * free * dicer,
                 per_cycle=[move(1, free, bound), spend(1, dicer)])
    cut = cycle(rate=hairpin.processing.cleavage * bound,
                per_cycle=[move(1, bound, dicer), form(1, fragment), form(1, remainder)],
                publish_extent=True)


bound = cell.stock(cytosol, "dicer1_trna_gln", U)
fragment = cell.stock(cytosol, "trna_gln_5prime_fragment", U)
remainder = cell.stock(cytosol, "trna_gln_dicer_remainder", U)
parts: tuple[Component, ...] = (
    GlnFragmentation(dicer=hairpin.active, free=trna, bound=bound, fragment=fragment, remainder=remainder),
)
start: dict[Stock, Quantity] = {bound: 0 * U, fragment: 0 * U, remainder: 0 * U}
