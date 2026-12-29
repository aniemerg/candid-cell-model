"""O43405. Does cochlin retention change talin-linked adhesion sites?

PMID 19013156 Table 1 reports SPR Kd 79.7, 94.5 and 110 nM for
isolated vWA2 on human I, II and IV respectively. Transfer ratios
only to mature cochlin with that domain exposed. Select accessible
trimers outside packed matrices. Assume one contact temporarily
excludes integrin engagement as a spatial limiting case, without
inferring overlapping epitopes or a change in cell shape.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l02_col2a1 import fibril
from runs.contributions.l02_col4a1 import secreted
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CochlinContact(MatrixContact):
    source = (
        "Assume equal unit on-rates and match the 2 T integrin "
        "residence on type II. Scale off-rates with SPR Kd."
    )


free = cell.stock(cytosol, "matrix_free_cochlin", U)
targets = (("i", collagen, 79.7), ("ii", fibril, 94.5), ("iv", secreted, 110.0))
bound = {name: cell.stock(cytosol, "cochlin_collagen_" + name, U) for name, _, _ in targets}
parts: tuple[Component, ...] = (
    Access(pool=free).named("cochlin_access"),
    *(CochlinContact(receptor=free, matrix=target, bound=bound[name], release=(0.5 * kd / 94.5) / T)
      .named("cochlin_bind_" + name) for name, target, kd in targets),
    synthesis(free, 0 * U / T, source="Optional secreted cohort."),
    degradation(free, 0.05 / T, source="Assume 20 T free matrix residence."),
)
# Vary type II while holding I and IV constant. Compare alpha11beta1
# contacts on I and alpha1beta1 on IV. Count each bound unit once in
# cochlin and once in its corresponding collagen trimer balance.
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, *bound.values())}
