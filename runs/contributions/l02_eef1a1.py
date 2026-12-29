"""GTP-dependent loss of EEF1A1 from the cytosolic face of lysosomes.

R-HSA-9626034 and R-HSA-9626038 extrapolate rat lysosome work
(PMID 20797626) to human cells. Reversible dissociation supplies the
accessible BPOZ2 client. Capture of that intermediate drives net release
by reducing rebinding. This ordering is a modeling choice. Each released
loaded factor holds one GTP, unavailable to eIF2 recycling. No hydrolysis
or inference about GTP-bound factor recognition by BPOZ2.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_abtb1 import client
from runs.contributions.l10_cyclase import gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GfapDisplacement(Component):
    source = (
        "Assume 1 T mean docked lifetime and competing capture on the "
        "BPOZ2 tagging scale at 1 U each partner. Assume fivefold longer "
        "GTP residence, and allow mobilization of 3 free pools per T."
    )
    docked: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    unload = parameter(0.2 / T, nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    access = share(accessible, capacity=limit * accessible, grant=proportional)
    dissociate = cycle(
        rate=release * docked,
        per_cycle=[move(1, docked, site), form(1, accessible)],
        publish_extent=True,
    )
    redock = cycle(
        rate=binding * accessible * site,
        per_cycle=[move(1, site, docked), spend(1, accessible)],
        publish_extent=True,
    )
    load = cycle(
        rate=capture * accessible * nucleotide,
        per_cycle=[move(1, accessible, loaded), spend(1, nucleotide)],
        publish_extent=True,
    )
    release_gtp = cycle(
        rate=unload * loaded,
        per_cycle=[move(1, loaded, accessible), form(1, nucleotide)],
        publish_extent=True,
    )


surface = cell.stock(lysosome, "surface_phosphogfap_eef1a1", U)
vacant = cell.stock(lysosome, "surface_phosphogfap", U)
loaded = cell.stock(cytosol, "eef1a1_gtp", U)
parts: tuple[Component, ...] = (
    GfapDisplacement(docked=surface, site=vacant, accessible=client,
                     nucleotide=gtp, loaded=loaded),
)
# Supply a preassembled cohort only for a GFAP-positive comparison.
start: dict[Stock, Quantity] = {surface: 0 * U, vacant: 0 * U, loaded: 0 * U}
