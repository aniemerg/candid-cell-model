"""A surface heparan cohort supplies two distinct lysosomal substrates.

Q8IWU6 rows 528648, 528658–9. Human Sulf1 (PMC2788855) and QSulf1
(PMC2172803, cellular HS versus monosaccharide assays) motivate selective
editing of a chain-internal GlcNS6S site rather than free GlcNAc-6S.
Track one eligible site per chain. N-sulfate and neighboring sugars stay
intact during editing. Model no change in uptake probability.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_sgsh import sulfated
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HeparanEditing(Component):
    source = (
        "Assume 1 T hydrolysis time at unit mature enzyme, matching SGSH. "
        "Water buffered. Pool uptake and trimming to expose the tracked "
        "residue into a 2 T delay on both branches. Only the edited terminus "
        "matches l09_sgsh.sulfated. Retain the alternative terminus explicitly "
        "because its downstream processing is outside this cohort."
    )
    active: Stock = reads_amount(U)
    original: Stock = reads_amount(U)
    edited: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    terminal: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    edit = cycle(
        rate=hydrolysis * active * original,
        per_cycle=[spend(1, original), form(1, edited), form(1, sulfate)],
        publish_extent=True,
    )
    deliver = flow(source=edited, target=terminal, rate=transit * edited, publish_total=True)
    bypass = flow(source=original, target=alternative, rate=transit * original, publish_total=True)


# Cytosol indexes surface tags, following l11_myosin. SULF1 and released
# sulfate are on the extracellular face, inaccessible to cytosolic pools.
active = cell.stock(cytosol, "external_active_sulf1", U)
original = cell.stock(cytosol, "surface_hs_glcns6s", U)
edited = cell.stock(cytosol, "surface_hs_glcns", U)
sulfate = cell.stock(cytosol, "external_sulfate", U)
alternative = cell.stock(lysosome, "hs_terminal_glcns6s", U)
processing = HeparanEditing(active=active, original=original, edited=edited, sulfate=sulfate,
                            terminal=sulfated, alternative=alternative)
supply = synthesis(active, 0.1 * U / T, source="Assume steady secretion and maturation at 1 U.")
loss = degradation(active, 0.1 / T, source="Assume 10 T lifetime as for SGSH.")
parts: tuple[Component, ...] = (
    processing, supply, loss,
    # The external pool is drawn by SLC13A1 in l08_slc13a1, the SLC26A2
    # exchange in l02_slc26a2 and now the SLC26A11 uptake in
    # l08_slc26a11_sulfate, and had no published split.
    Access(pool=sulfate).named("external_sulfate_access"),
)
# Add original sites alongside the pre-existing SGSH pulse. Count one
# 6-O sulfate among original, alternative or released for each new site.
start: dict[Stock, Quantity] = {
    active: 1 * U, original: 0 * U, edited: 0 * U, sulfate: 0 * U, alternative: 0 * U,
}
