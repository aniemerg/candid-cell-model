"""R-HSA-2002428. Share active ADAMTS2 across pN-collagen cohorts.

PMID 12646579 reports secreted processed 132 kDa ADAMTS2 and
N-propeptide cleavage of type I and III substrates. Select C-first
processing. Track type III and LH2-modified I, plus the PCPE1-mediated
fraction of unmodified type I. Other type I input via l01_pcolce2
retains implicit N processing. Exclude cartilage paralogs. One
cleavage event lumps all three chains per trimer and releases one
set of N-propeptides. Do not require intact peptide trimers.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l02_fkbp14 import cleaved
from runs.contributions.l02_hydroxyallysine import tip
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NProteinaseAccess(Component):
    source = "Allow three unit pN substrate demands plus turnover of free enzyme."
    free: Stock = reads_amount(U)
    limit = parameter(4 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)


class NTerminalProcessing(Component):
    source = (
        "O95450. Assume one active metalloprotease per pN trimer, "
        "BMP1-like 1 T encounter at unit enzyme followed by 1 T "
        "occupied residence. Assume immediate type I fibril access "
        "after cleavage. Water and catalytic metals buffered."
    )
    free: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    cut = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=capture * free * precursor,
                   per_cycle=[move(1, precursor, held), spend(1, free)])
    process = cycle(rate=cut * held,
                    per_cycle=[move(1, held, product), form(1, free), form(1, fragment)],
                    publish_extent=True)


active = cell.stock(cytosol, "extracellular_active_adamts2", U)
pn_lys = cell.stock(cytosol, "pn_collagen_i_tip_lys", U)
pn_hyl = cell.stock(cytosol, "pn_collagen_i_tip_hyl", U)
third = cell.stock(cytosol, "collagen_iii_nc_cleaved", U)
first_fragment = cell.stock(cytosol, "collagen_i_n_propeptide_set", U)
third_fragment = cell.stock(cytosol, "collagen_iii_n_propeptide_set", U)
parts: tuple[Component, ...] = (
    NProteinaseAccess(free=active),
    # ADAMTS2 and ADAMTS14 (l02_adamts14) both draw on the pN-collagen I pools.
    Access(pool=pn_lys).named("pn_collagen_i_lys_access"),
    Access(pool=pn_hyl).named("pn_collagen_i_hyl_access"),
    synthesis(active, 0.05 * U / T, source="Assume secretion and processing balance unit free enzyme."),
    degradation(active, 0.05 / T, source="Borrow extracellular BMP1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pn_lys, pn_hyl, third, first_fragment, third_fragment)}
start[active] = 1 * U
for label, substrate, product, fragment in (
    ("i_lys", pn_lys, collagen, first_fragment),
    ("i_hyl", pn_hyl, tip, first_fragment),
    ("iii", cleaved, third, third_fragment),
):
    held = cell.stock(cytosol, "adamts2_pn_collagen_" + label, U)
    start[held] = 0 * U
    parts += (NTerminalProcessing(free=active, precursor=substrate, held=held,
                                  product=product, fragment=fragment).named("adamts2_" + label),)
# Supply matched pN-I(Hyl) pulses and vary pN-III. Compare LOX access.
# Include each occupied form in both its collagen and ADAMTS2 totals.
