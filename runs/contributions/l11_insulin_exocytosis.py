"""Docked insulin granules fuse through assembled STX1A:SNAP25:VAMP2 sets.

At fixed calcium and cortical granules vary the assembled SNARE sets or
NSF and compare external insulin, INSR occupancy and the sets left for
SYT1-triggered fusion. Each release turns one trans set into one cis
set, which the shared NSF reset returns to VAMP2, syntaxin and SNAP25.
Count insulin once across cortical and outside. Implemented, not exercised.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, move, parameter, reads_amount, reads_flow
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_ins_granule import cortical, potentiation
from runs.contributions.l06_insr import insulin
from runs.contributions.l11_ston2 import cis
from runs.contributions.l11_zdhhc17 import assembled


class GranuleSnareFusion(Component):
    source = (
        "R-HSA-265166 Q16623, P63027, P60880. Sadoul et al. 1995 "
        "J Cell Biol 128:1019 SNAP-25 and Regazzi et al. 1995 EMBO J "
        "14:2723 VAMP-2 are required for calcium-induced insulin "
        "release from permeabilized insulin-secreting cells. Use the "
        "assembled set of l11_zdhhc17 as one pooled STX1A, SNAP25, "
        "VAMP2 unit per granule equivalent, not a count of complexes "
        "per granule. Granule and surface membrane are not "
        "distinguished within a set. Borrow the l11_ston2 unit "
        "encounter and nondepleting calcium gate with 1 U midpoint. "
        "The CACNA2D2, CACNB2 and CACNB3 regulators act only through "
        "the cytosolic calcium read here. The earlier lumped release "
        "in l01_ins_granule assumed available machinery. Scale it by "
        "residual, zero by default, so release needs assembled sets. "
        "Set residual to 1 to restore it. PKA licensing and transit "
        "stay in l01_ins_granule, the cis reset in l11_ston2."
    )
    cortical: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    lumped: Flow = reads_flow(U / T)
    encounter = parameter(1 / (U * T), nonnegative=True)
    residual = parameter(0, within=(0, 1))
    implicit = control(target=lumped, replace=lumped.baseline * residual)
    fuse = cycle(rate=encounter * cortical * trans * signal / (1 * U + signal),
                 per_cycle=[move(1, cortical, outside), move(1, trans, cis)], publish_extent=True)


parts: tuple[Component, ...] = (
    GranuleSnareFusion(cortical=cortical, outside=insulin, trans=assembled, cis=cis,
                       signal=calcium, lumped=potentiation.release).named("l11b_insulin_snare_fusion"),
)
start: dict[Stock, Quantity] = {}
