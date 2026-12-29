"""Reactome R-HSA-70501, P11498, human PC structure Mol Cell
82:4116 (2022). Follow a new cohort through mitochondrial import.
Approximate the tetramer as two dimers and permit biotin loading
only after assembly. Each tetramer contributes four independent
sites to l03_pc. That module owns retirement of resting sites.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l03_pc import apo
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class PcAssembly(Component):
    source = (
        "Assume common TOM/PAM/MPP route, rapid folding and sequential "
        "pairing with 1 T monomer or dimer depletion time at 1 U. "
        "Neglect dissociation and intermediate loss over the pulse."
    )
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=association * chain * chain,
                 per_cycle=[spend(2, chain), form(1, pair)])
    assemble = cycle(rate=association * pair * pair,
                     per_cycle=[spend(2, pair), form(4, sites)], publish_extent=True)


message = cell.stock(cytosol, "pc_message", U)
engaged = cell.stock(cytosol, "pc_engaged_ribosome", U)
precursor = cell.stock(cytosol, "pre_pc", U)
chain = cell.stock(matrix, "pc_monomer", U)
pair = cell.stock(matrix, "pc_dimer", U)
delivery, initial = matrix_delivery("pc", precursor, chain)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_pc"),
    *delivery, PcAssembly(chain=chain, pair=pair, sites=apo),
)
# At matched biotin input compare PCCA loading and citrate production.
# Count one imported chain per free monomer, two per pair and one
# per downstream site including cumulative retirement.
start: dict[Stock, Quantity] = {
    **initial, message: 0 * U, engaged: 0 * U, precursor: 0 * U, chain: 0 * U, pair: 0 * U,
}
