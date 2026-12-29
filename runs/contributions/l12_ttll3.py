"""Reactome 99 R-HSA-8867370 narrowed to human initiation.
Q9Y4R7 and PMID 19531357 support TTLL3 activity and competition
with glutamylation. Borrow site overlap from model organisms for
one beta-tail site class. PMC5488916 describes inactive human TTLL10,
so retain monoglycine and omit elongation. No alpha-tail preference
switch resolved. Use the optional ciliated-cell enzyme pulse only.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l08_ttll7 import bare
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Glycylation(Component):
    source = (
        "Pool TTLL3 and TTLL8 in equivalent active TTLL3 units. Assume "
        "the same 1/T ligation hazard as TTLL7 at unit inputs, with "
        "a joint site ceiling of 2/T. Buffer protons and neglect removal. "
        "CCP5 restores glutamylated sites to the competing acceptor pool."
    )
    enzyme: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(tail, capacity=limit * tail, grant=proportional)
    ligation = parameter(1 / (U * U * U * T), nonnegative=True)
    add = cycle(rate=ligation * enzyme * tail * gly * atp,
                per_cycle=[move(1, tail, product), spend(1, gly), move(1, atp, adp), form(1, pi)],
                publish_extent=True)


enzyme = cell.stock(cytosol, "active_ttll3_ttll8_equivalents", U)
product = cell.stock(cytosol, "beta_tubulin_branch_gly", U)
reaction = Glycylation(enzyme=enzyme, tail=bare, product=product,
                       gly=glycine, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(enzyme, 0 * U / T, source="Optional finite ciliated-cell input."),
    degradation(enzyme, 0.05 / T, source="Borrow TTLL7 lifetime."),
)
# Bare plus beta Glu-marked plus product is fixed. Each product holds one Gly.
start: dict[Stock, Quantity] = {enzyme: 0 * U, product: 0 * U}
