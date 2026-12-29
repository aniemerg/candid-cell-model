"""Resolve sequential H2AR3 methyl transfers by nuclear PRMT5.

R-HSA-5216234, PMIDs 15485929 and 18404153. COPRS targeting to
H2A is a hypothesis extrapolated from H4. Use the existing COPRS,
CCND1-CDK4 and phospho-T5 WDR77 assembly. Mouse cell H2AR3me2s
(PMC3874197) motivates the endpoint. Select a nuclear exchange cohort,
omitting cytoplasmic modification. Treat me1 as accessible regardless
of the first writer. No H4 reader affinity assumed for the H2A product.

With limiting writer compare H4R3 symmetric product and PRMT6
availability at equal SAM with different displaced dimer pulses.
Count one writer and one R3 per encounter. Unmodified plus me1
plus me2s plus all occupied R3 sites remains four U. Each transfer
uses one SAM, releases SAH and restores intact COPRS complex.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_coprs import h4_writer
from runs.contributions.l07_h2ar3 import ExposedR3, R11Transfer, bare, mono, displaced, sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class R3Capture(ExposedR3):
    source = "Assume PRMT6 exposure scaling and 2 T residence at either methyl state."


class SymmetricTransfer(R11Transfer):
    source = "Assume H2A R11 transfer scale of 0.25/T at unit SAM, distributive release."


first, second, symmetric = (
    cell.stock(nucleus, key, U)
    for key in ("coprs_prmt5_h2ar3", "coprs_prmt5_h2ar3me1", "h2ar3me2s")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (first, second, symmetric)}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=bare).named("h2ar3_free_access"),
    RemodelerAccess(pool=h4_writer).named("coprs_prmt5_access"),
)
for i, (substrate, held, product) in enumerate(((bare, first, mono), (mono, second, symmetric))):
    parts += (
        R3Capture(sites=substrate, enzyme=h4_writer, accessible=displaced,
                  held=held).named(f"prmt5_h2ar3_capture_{i}"),
        SymmetricTransfer(complexed=held, donor=sam, spent=sah, enzyme=h4_writer,
                          marked=product).named(f"prmt5_h2ar3_transfer_{i}"),
        RemodelerAccess(pool=held).named(f"prmt5_h2ar3_access_{i}"),
    )
