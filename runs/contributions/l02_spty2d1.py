"""Q68D10. Can tetramer preservation spare HIRA and DAXX capacity?

PMID 26109053 measured 65.9 kDa for a human Spt2 C-terminal
domain complex, consistent with one per H3/H4 tetramer. Transfer
stoichiometry and the yeast recycling interpretation to a displaced
human H3.3 cohort with unmodified K9 sites. Assume intact return
requires no further tracked chaperone and the transient soluble
tetramer otherwise separates into two HIRA/DAXX-eligible dimers.
No variant specificity inferred. DNA sites and Spt6 permissive.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import delivery_sources
from runs.contributions.l07_daxx import k9_free, variant
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class TetramerReturn(Component):
    source = "Match the HIRA 1 T unit encounter and return scales. Assume 1 T unprotected lifetime."
    available: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    dimers: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(1 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    split = cycle(rate=exchange * displaced, per_cycle=[spend(1, displaced), form(2, dimers)])
    protect = cycle(rate=capture * available * displaced,
                    per_cycle=[move(1, available, held), spend(1, displaced)])
    restore = cycle(rate=release * held,
                    per_cycle=[move(1, held, available), form(2, sites)], publish_extent=True)


free, displaced, held = states = tuple(cell.stock(nucleus, name, U) for name in (
    "available_spty2d1", "displaced_h33_h4_tetramer", "spty2d1_h33_h4_tetramer",
))
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=free).named("spty2d1_access"),
    RemodelerAccess(pool=displaced).named("displaced_tetramer_access"),
    TetramerReturn(available=free, displaced=displaced, held=held, dimers=variant, sites=k9_free),
    synthesis(free, 0 * U / T, source="Optional imported Spt2 pulse."),
    degradation(free, 0.05 / T, source="Borrow CHD2 free lifetime of 20 T."),
)
# Replace 2 U k9_free with 1 U displaced and vary free Spt2.
# Compare DAXX tagging and HIRA occupancy. Count displaced and held
# twice in K9 totals and held once in Spt2.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# Human SPTY2D1 (UniProtKB Q68D10, GO:0005654 nucleoplasm, IDA) supplies TetramerReturn.
# SPTY2D1 associates with histones H3 and H4. Consider the available nuclear chaperone before
# binding a histone tetramer. Structural work on a fragment cannot specify full-chain
# affinity. PMID 23378026 and 26109053.
# Supply the histone chaperone before recruitment to an H3-H4 tetramer. Apply one folding step
# before effective nuclear entry.
# Human Protein Atlas hepatocytes, ENSG00000179119, 31.9 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 685/400 T from the UniProt chain length. Select SPTY2D1 in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "SPTY2D1", free, location="nucleus", route="fold_entry",
    resident=True, residues=685, ncpm=31.9, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
