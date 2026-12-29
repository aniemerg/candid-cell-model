"""Q8N187. Conditional cortical CaRF response at BDNF promoter IV.

PMID 11832226, neuronal reporter assays (older promoter III name),
and PMID 20519520, mouse cortex exon IV transcripts. Transfer only
to a cortical-like cell. Treat MeCP2 and CaRF footprints as exclusive
on the shared promoter, assuming methylation permits CaRF when MeCP2
is absent. Let calcium modulate transactivation without a requirement
for direct calcium binding or for CaRF in all calcium responses.

Compare equal promoter and MeCP2 inputs with and without CaRF over a
shared calcium pulse. Count promoter once across vacant, repressed
and CaRF states. The occupied state replaces the vacant basal output.
Follow the same BDNF message through translation, two chains per
mature dimer, and existing TrkB-dependent S6 marking.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l04_tead1 import TeadOccupancy
from runs.contributions.l07_mecp2 import promoter, message
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class CarfContact(TeadOccupancy):
    source = "Assume MeCP2-like 1/(U T) capture and 2 T dwell with stable nuclear CaRF."


class CorticalBdnf(Component):
    source = (
        "Use bulk calcium as a proxy for fast neuronal signaling. Borrow "
        "NOS1 1 U half response and assume at most double basal weight "
        "on CaRF-bound units, with BDNF processing and export implicit."
    )
    bound: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    pol: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    gain = parameter(1, nonnegative=True)
    _weight = bound * (1 + gain * signal / (half + signal))
    output = flow(source=external("implicit_nucleotides"), target=rna,
                  rate=ac.elongation.turnover * pol * _weight / (actb + aldh2 + 1 * U),
                  publish_total=True)


factor = cell.stock(nucleus, "cortical_carf", U)
bound = cell.stock(nucleus, "bdnf_carf", U)
parts: tuple[Component, ...] = (
    CarfContact(factor=factor, site=promoter, occupied=bound),
    RemodelerAccess(pool=promoter).named("bdnf_iv_access"),
    CorticalBdnf(bound=bound, signal=calcium, pol=ac.productive,
                 actb=tx.actb_available, aldh2=tx.aldh2_available, rna=message),
)
start: dict[Stock, Quantity] = {factor: 0 * U, bound: 0 * U}
