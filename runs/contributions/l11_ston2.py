"""STON2 recovers SYT1 for another calcium-gated SNARE cycle.

Compare cis complexes and PICALM retrieval at equal KIF1A delivery.
Count one sensor through surface, bound, captured, entered and ready.
Count one STON2 in bound, captured and entered, plus a neck in captured.
Each cis unit retains VAMP2, SNAP25 and STX1 until shared NSF resets it.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l08_vglut1 import vesicle
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_aak1 import neck, bud, amph, dynamin, membrane
from runs.contributions.l11_cog import nsf
from runs.contributions.l11_gapvd1 import coated
from runs.contributions.l11_kiaa0319 import DirectSelection
from runs.contributions.l11_picalm import SnareSelection, surface as vamp
from runs.contributions.l11_zdhhc17 import assembled, syntaxin, available
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SensorCapture(SnareSelection):
    source = (
        "R-HSA-8863463 PMID 16459302 neuronal STON2-dependent SYT1 "
        "retrieval to recycling vesicles. One effective sensor per "
        "adaptor, assume PICALM encounter, escape and sorting scales. "
        "Hepatocyte STON1 totals cannot set neuronal STON2."
    )


class SensorEntry(DirectSelection):
    source = "Assume STON2-SYT1 uses the assembled AP2 neck with KIAA0319 scission kinetics."


class SensorFusion(Component):
    source = (
        "PMID 12119360 reconstituted SYT1 and VAMP2 with STX1/SNAP25. "
        "Assume a competent neuronal cohort with other factors permissive. "
        "One sensor equivalent per assembled set, rapid nondepleting Ca "
        "gate with assumed 1 U midpoint and unit maximal encounter rate. "
        "Borrow l11_cog NSF reset with one pooled ATP turnover, implicit "
        "alpha-SNAP and buffered water. No transmitter stoichiometry."
    )
    sensor: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    snap: Stock = reads_amount(U)
    stx: Stock = reads_amount(U)
    vamp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    fuse = cycle(rate=encounter * sensor * trans * signal / (1 * U + signal),
                 per_cycle=[move(1, sensor, exposed), move(1, trans, cis)], publish_extent=True)
    reset = cycle(rate=turnover * enzyme * cis * atp,
                  per_cycle=[move(1, cis, vamp), form(1, stx), form(1, snap), move(1, atp, adp), form(1, pi)],
                  publish_extent=True)


ready = cell.stock(vesicle, "syt1", U)
ston, surface, bound, captured, entered, cis = (
    cell.stock(cytosol, name, U) for name in (
        "available_ston2", "surface_syt1", "ston2_syt1", "ston2_syt1_neck", "internal_ston2_syt1",
        "cis_snap25_syntaxin1_vamp2",
    )
)
parts: tuple[Component, ...] = (
    SensorCapture(free=ston, surface=surface, bound=bound, internal=entered, ready=ready),
    SensorEntry(surface=bound, pit=neck, captured=captured, internal=entered, membrane=bud,
                patch=coated, epsin=membrane, coat=lattice, adaptor=amph, team=dynamin,
                donor=gtp, released=gdp, pi=phosphate_c),
    SensorFusion(sensor=ready, exposed=surface, trans=assembled, cis=cis, signal=calcium,
                 enzyme=nsf, snap=available, stx=syntaxin, vamp=vamp, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(ston, 0 * U / T, source="Optional neuronal STON2 pulse."),
    degradation(ston, 0.05 / T, source="Borrow PICALM 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ready, ston, surface, bound, captured, entered, cis)}
