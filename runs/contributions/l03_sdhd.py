"""O14521, PMID 37098072, R-HSA-9855252. Count one SDHC
and one SDHD coordinating one heme b per human complex II
membrane anchor. Select heme-containing complexes without
assuming heme lies on the direct electron transfer path.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_fech import product
from runs.contributions.l03_sdhb import anchor
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class SuccinateAnchor(Component):
    source = (
        "Lump membrane pairing with heme capture. Assume rapid "
        "sorting after TOM passage and unit joining demand at "
        "unit inputs as for COX10. Omit orphan loss over this "
        "pulse. l03_sdhb retires the assembled anchor with II."
    )
    c: Stock = reads_amount(U)
    d: Stock = reads_amount(U)
    heme: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    pairing = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=pairing * c * d * heme,
                     per_cycle=[spend(1, c), spend(1, d), spend(1, heme), form(1, assembled)],
                     publish_extent=True)


message, engaged, precursor, outer = (
    cell.stock(cytosol, "sdhd_" + label, U) for label in ("mrna", "ribosomes", "precursor", "tom_bound")
)
c = cell.stock(matrix, "inserted_sdhc", U)
d = cell.stock(matrix, "inserted_sdhd", U)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_sdhd"),
    TomTransit(pore=free, cargo=precursor, engaged=outer, delivered=d).named("sdhd_passage"),
    SuccinateAnchor(c=c, d=d, heme=product, assembled=anchor),
    Access(pool=product).named("matrix_heme_b_access"),
)
# Replace one preformed anchor with free C and D. Vary FECH supply
# and compare fumarate formation with COX10 heme O output. Each
# anchor retains a single FECH-derived iron in addition to SDHB Fe-S.
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, precursor, outer, c, d)}
