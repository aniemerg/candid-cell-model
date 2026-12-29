"""Q9GZT3, R-HSA-9837034, PMIDs 22661577 and 39134711.
Use a 1:1 matrix LRPPRC-SLIRP unit. Keep the separate nuclear
LRPPRC export cohort outside this balance. l12_lrpprc owns
template binding and ribosome delivery. l03_matrix_decay acts
on unprotected messages.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_lrpprc import carrier
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MatrixCarrierAssembly(Component):
    source = (
        "Assume rapid folding after MPP and capture at the unit "
        "matrix assembly slope. Retain paired SLIRP through repeated "
        "template delivery. Neglect partner turnover over the pulse."
    )
    adaptor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=joining * adaptor * partner,
                 per_cycle=[move(1, adaptor, assembled), spend(1, partner)], publish_extent=True)


message, engaged, precursor = (
    cell.stock(cytosol, "slirp_" + label, U) for label in ("mrna", "ribosomes", "precursor")
)
free = cell.stock(matrix, "unpaired_slirp", U)
partner = cell.stock(matrix, "unpaired_matrix_lrpprc", U)
# PMID 29449567 row 4449. Nondividing hepatocyte mean total
# half-life (65.54 and 59.736 h) as proxy at local 10 min/T.
loss = 0.693147 / (62.638 * 6 * T)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("slirp", precursor, free)
parts += (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_slirp"),
    MatrixCarrierAssembly(adaptor=free, partner=partner, assembled=carrier),
    Access(pool=free).named("unpaired_slirp_access"),
    degradation(free, loss, source="Borrow whole protein loss. Free SLIRP could be less stable."),
)
# Split starting carrier into equal unpaired inputs. With limiting
# SLIRP compare degraded message and MRPS10 output. One partner
# per new carrier remains present in free and RNA-bound forms.
start.update({s: 0 * U for s in (message, engaged, precursor, free, partner)})
