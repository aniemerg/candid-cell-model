"""GARS1 molecules holding two ATP are unavailable for tRNA charging.
A full condensation and hydrolysis cycle converts one net ATP to AMP
and PPi. Track two adenylates per occupied site or free Ap4A. Separate
this cytosolic cohort from nuclear KARS1 and mitochondrial NUDT2.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_glytrna import gars, atp_c, amp, ppi
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class DinucleotideCycle(Component):
    source = (
        "P41250 RHEA:34935 PMID 19710017 human GlyRS direct condensation "
        "independent of glycine. NCBI Gene 318 human NUDT2 asymmetric "
        "hydrolysis, water buffered. At 1 U ATP assume a minor side "
        "route loading at 0.05/T per site versus 1/T reference charging. "
        "Borrow 1 T completion and 1/(U T) hydrolysis, uncalibrated."
    )
    ligase: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    capture = parameter(0.05 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * ligase * atp * atp,
                 per_cycle=[move(1, ligase, occupied), spend(2, atp)])
    condense = cycle(rate=turnover * occupied,
                     per_cycle=[move(1, occupied, ligase), form(1, signal), form(1, ppi)], publish_extent=True)
    hydrolyze = cycle(rate=cleavage * hydrolase * signal,
                      per_cycle=[spend(1, signal), form(1, amp), form(1, atp)], publish_extent=True)


complexed = cell.stock(cytosol, "gars1_two_atp", U)
ap4a = cell.stock(cytosol, "ap4a", U)
nudt2 = cell.stock(cytosol, "active_nudt2", U)
parts: tuple[Component, ...] = (
    Access(pool=gars).named("cytosolic_gars1_access"),
    DinucleotideCycle(ligase=gars, occupied=complexed, hydrolase=nudt2, signal=ap4a,
                      atp=atp_c, amp=amp, ppi=ppi),
    synthesis(nudt2, 0.025 * U / T, source="Assume cytosolic activity sites matched to GARS1."),
    degradation(nudt2, 0.05 / T, source="Borrow GARS1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {complexed: 0 * U, ap4a: 0 * U, nudt2: 0.5 * U}
