"""R-HSA-9985674, PMID 29033127 dimeric TEFM core in human
elongation complexes. Supply extra dimers to l03_lsp after
translation and matrix import. Assume pairing precedes engagement.
PMID 35579278 EV2 Tab3 row 8321 hepatocyte median 23100 copies
per cell across three samples would give at most 11550 dimers at
that median. Unknown active fraction, ploidy and U conversion.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_lsp import factor
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class TefmAssembly(Component):
    source = (
        "Assume stable dimers with a unit chain depletion hazard "
        "at 1 U free subunits to match LSP engagement timescale."
    )
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    k = parameter(0.5 / (U * T), nonnegative=True)
    pair = cycle(rate=k * chain * chain, per_cycle=[spend(2, chain), form(1, dimer)],
                 publish_extent=True)


message, inactive, engaged, cargo = (
    cell.stock(cytosol, "tefm_" + suffix, U)
    for suffix in ("mrna", "inactive", "ribosomes", "precursor")
)
chain = cell.stock(matrix, "tefm_monomer", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
# Use the TFAM transit approximation. Keep basal mature supply intact.
parts, start = matrix_delivery("tefm", cargo, chain)
parts += (
    tr.MessageDecay(message=message, inactive=inactive).named("tefm_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=cargo).named("translate_tefm"),
    TefmAssembly(chain=chain, dimer=factor),
    Access(pool=chain).named("tefm_monomer_access"),
    degradation(chain, 0.05 / T, source="Assume free dimer lifetime for monomers."),
)
# Vary TEFM message at fixed TFB2M. Count each released leader
# as one free, paired or degraded imported chain. Both free and
# POLRMT-bound dimers count twice. Compare short RNA vs Glu-ND6.
start.update({s: 0 * U for s in (message, inactive, engaged, cargo, chain)})
