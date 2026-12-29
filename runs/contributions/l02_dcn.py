"""R-HSA-2327909. PMID 11259413 demonstrates competition of
decorin and biglycan on VI. PMID 11874457 reports multiple type II
binding sites in a peptide assay. Coarse-grain one accessible patch
per incorporated COMP-generated pair and one contact per VI tetramer.
Treat both as reversible sinks for extracellular mature decorin.

At fixed VI input, more type II incorporation can release VI for
biglycan by drawing away decorin. Count two type II trimers per
occupied patch, four of each VI chain per bound tetramer, and one
decorin core per complex. No hepatocyte-to-cartilage scaling.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l02_col6 import secreted
from runs.contributions.l02_comp import pairs
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DecorinAccess(Component):
    source = "Assume two extracellular decorin pools/T across the selected partners."
    core: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(core, capacity=limit * core, grant=proportional)


class DecorinRetention(ProteoglycanRetention):
    source = (
        "PMIDs 11259413 and 11874457. Match biglycan 1/(U T) binding "
        "and 4 T residence to isolate abundance effects."
    )


dcn = cell.stock(cytosol, "matrix_decorin", U)
ii = cell.stock(cytosol, "matrix_decorin_collagen_ii_pair", U)
vi = cell.stock(cytosol, "matrix_decorin_collagen_vi", U)
parts: tuple[Component, ...] = (
    DecorinAccess(core=dcn),
    DecorinRetention(core=dcn, partner=pairs, bound=ii).named("decorin_ii"),
    DecorinRetention(core=dcn, partner=secreted, bound=vi).named("decorin_vi"),
)
start: dict[Stock, Quantity] = {dcn: 0 * U, ii: 0 * U, vi: 0 * U}
