"""R-HSA-4084910. Alternative beta1 partners on type II collagen.

PMIDs 11572855 and 12496264 support collagen recognition with
subtype-dependent preferences. Use equal effective rates for the
actin-coupled comparison because isolated I-domain preferences
need not rank full receptor engagement across expression contexts.
The optional receptor pools retain their existing talin and ICAP1
rules. Do not pool unassembled alpha chains with surface receptors.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_col16a1 import engaged as alpha1
from runs.contributions.l02_col22a1 import engaged as alpha2
from runs.contributions.l02_itga11 import engaged as alpha11
from runs.contributions.l02_col2a1 import fibril
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrixContact(Component):
    source = (
        "One exposed contact per intact trimer, ions buffered. Borrow "
        "alpha10beta1 1 T unit encounter and 2 T residence while "
        "talin-associated. Retain existing receptor and matrix caps."
    )
    receptor: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * receptor * matrix,
                 per_cycle=[move(1, receptor, bound), spend(1, matrix)], publish_extent=True)
    unbind = cycle(rate=release * bound, per_cycle=[move(1, bound, receptor), form(1, matrix)])


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for alpha, engaged in ((1, alpha1), (2, alpha2), (11, alpha11)):
    contact = cell.stock(cytosol, f"itga{alpha}_itgb1_talin_collagen_ii", U)
    start[contact] = 0 * U
    parts += (MatrixContact(receptor=engaged, matrix=fibril,
                            bound=contact).named(f"alpha{alpha}_type_ii"),)
# Vary type II delivery at fixed receptor composition and compare
# type XVI, XXII and I contacts. Each occupied state counts one talin,
# one receptor and three COL2A1 chains. Hepatocyte total alpha copies
# and half-lives (PMIDs 35579278, 29449567) do not set cartilage pulses.
