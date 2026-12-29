"""Early cytosolic BH4 synthesis supplies the existing two SPR reductions.

Human GCH1 EC 3.5.4.16 converts ten-carbon GTP to dihydroneopterin
triphosphate and formate. PTS Q03393 RHEA:22048 liberates all three
phosphates together for PRUNE1. SPR then supplies shared BH4 to PAH,
AGMO and TPH2. Buffer water, protons and catalytic metals. A pulse
of active GCH1 selects de novo entry without assuming GCH1 regulation.
MAR04833. Compare formate available to MTHFD1 and delayed PTS supply.
Count C10 before deformylation and C9 afterward, carrying triphosphate
through each occupied site. Include both occupied pools alongside free
and GFRP-bound sites. Assume only free sites retire or bind regulator.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l05_lss import formate
from runs.contributions.l05_spr import precursor
from runs.contributions.l09_prune1 import p3
from runs.contributions.l10_cyclase import gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PterinEntry(Component):
    source = (
        "PMID 10531334, recombinant human PTPS, apparent substrate Km "
        "8.1 µM per UniProt. Use 0.081 U at assumed 100 µM/U. "
        "P30793 PDB 1FB1 human decamer, track Zn-loaded site equivalents. "
        "Assume three sequential stages at 3/T each when saturated, "
        "preserving effective GCH1 maximum 1/T. A first-step 3 U scale "
        "gives total mean time T*(1 + 1 U/GTP) absent competing demands, "
        "matching l06_gchfr 116 µM midpoint (PMID 2500984). Use 1/T "
        "PTS turnover without converting mass-specific Vmax."
    )
    cyclase: Stock = reads_amount(U)
    synthase: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    deformylated: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    triphosphate: Stock = reads_amount(U)
    entry = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    open_ring = cycle(
        rate=3 * entry * cyclase * nucleotide / (3 * U + nucleotide),
        per_cycle=[spend(1, cyclase), move(1, nucleotide, opened)],
        publish_extent=True,
    )
    release_formate = cycle(
        rate=3 * entry * opened,
        per_cycle=[move(1, opened, deformylated), form(1, carbon)],
        publish_extent=True,
    )
    close_ring = cycle(
        rate=3 * entry * deformylated,
        per_cycle=[move(1, deformylated, intermediate), form(1, cyclase)],
        publish_extent=True,
    )
    convert = cycle(
        rate=turnover * synthase * intermediate / (0.081 * U + intermediate),
        per_cycle=[move(1, intermediate, product), form(1, triphosphate)],
        publish_extent=True,
    )


gch1 = cell.stock(cytosol, "active_gch1", U)
pts = cell.stock(cytosol, "active_pts", U)
dhntp = cell.stock(cytosol, "dihydroneopterin_triphosphate", U)
opened = cell.stock(cytosol, "gch1_formamidopyrimidine_triphosphate", U)
deformylated = cell.stock(cytosol, "gch1_diaminopyrimidine_triphosphate", U)
route = PterinEntry(
    opened=opened, deformylated=deformylated,
    cyclase=gch1, synthase=pts, nucleotide=gtp, intermediate=dhntp,
    carbon=formate, product=precursor, triphosphate=p3,
)
parts: tuple[Component, ...] = (
    route,
    synthesis(gch1, 0 * U / T, source="Optional cohort of active GCH1."),
    synthesis(pts, 0.05 * U / T, source="Assume steady 0.5 U as for SPR."),
    *(degradation(e, 0.1 / T, source="Borrow SPR active lifetime of 10 T.") for e in (gch1, pts)),
)
start: dict[Stock, Quantity] = {gch1: 0 * U, pts: 0.5 * U, dhntp: 0 * U,
                                opened: 0 * U, deformylated: 0 * U}
