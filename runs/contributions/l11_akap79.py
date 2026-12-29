"""Beta-cell comparison after extracellular GLP-1 input. Vary
available AKAP79 and follow free cAMP, PKIG capture and MYRIP
phosphorylation. Each holo unit holds two catalytic equivalents,
each stage one scaffold pair, half-loaded two cAMP, spent four.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l03_pkig import resting, active, camp
from runs.contributions.l05_iqgap1 import free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaAnchor(SkaPairing):
    source = (
        "PMID 12938160 beta-cell IQGAP1-AKAP79 complex. Model one "
        "available AKAP5 anchoring position per IQGAP1, distinct from "
        "preoccupied calcineurin sites. Borrow IQGAP1 1/(U T) capture "
        "and assume 2 T residency without kinase."
    )


class AnchoredRelease(Component):
    source = (
        "R-HSA-381707. Choose RII dimer with two catalytic alpha units "
        "from existing resting equivalents. Lump two cAMP binding events "
        "per regulatory chain. Assume sequential filling at 1/(U² T), "
        "rapid catalytic release on full occupancy and ligand recovery "
        "at 0.5/T. Regulatory dimer stays implicit in anchoring position, "
        "bulk active alpha reset remains with l03_pkig. Hold scaffolds "
        "stable. Do not infer beta-cell U from liver abundance."
    )
    anchor: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    half: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    build = cycle(rate=capture * anchor * idle * idle,
                  per_cycle=[move(1, anchor, holo), spend(2, idle)])
    detach = cycle(rate=release * holo, per_cycle=[move(1, holo, anchor), form(2, idle)])
    first = cycle(rate=binding * holo * signal * signal,
                  per_cycle=[move(1, holo, half), spend(2, signal)])
    reverse = cycle(rate=release * half, per_cycle=[move(1, half, holo), form(2, signal)])
    second = cycle(rate=binding * half * signal * signal,
                   per_cycle=[move(1, half, spent), spend(2, signal), form(2, catalytic)],
                   publish_extent=True)
    recover = cycle(rate=release * spent, per_cycle=[move(1, spent, anchor), form(4, signal)])


site, pair, holo, partial, spent = stocks = tuple(cell.stock(cytosol, name, U) for name in (
    "akap79_pka_sites", "akap79_iqgap1", "akap79_iqgap1_r2c2", "akap79_iqgap1_r2c2_camp2",
    "akap79_iqgap1_r2_camp4"))
parts: tuple[Component, ...] = (
    BetaAnchor(first=site, second=free, pair=pair),
    AnchoredRelease(anchor=pair, idle=resting, holo=holo, half=partial, spent=spent,
                    signal=camp, catalytic=active),
    Access(pool=pair).named("akap79_anchor_access"),
    Access(pool=holo).named("akap79_holo_access"),
    Access(pool=partial).named("akap79_half_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
