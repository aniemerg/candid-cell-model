"""UPF-Q15388-Q9NS69. TOMM20 comes and goes on the TOMM22-holding TOM core.

UniProt Q15388 function: TOMM20, together with TOMM22, is the transit
peptide receptor on the outer membrane and passes preproteins to the
TOMM40 pore. In the human complex TOMM22 sits in the stable core with
TOMM40 and the small TOMs, while TOMM20 is held loosely and is lost
from the core on gentle isolation (PMID 18331822, HeLa mitochondria).

l03_samm50 docks unpaired membrane TOMM20 onto a TOMM22-holding core
to finish an entry site, and counted that as final. Here a finished
resting site lets its TOMM20 go again and returns to the
core-awaiting-receptor state, from which l03_samm50 re-docks it. The
receptor total is conserved between unpaired and docked forms.

Another component sees the entry sites that every TomTransit client,
PINK1 capture and the TOMM70 handoff draw on now depend on how much
unpaired TOMM20 is around. Parkin marks only unpaired TOMM20
(l09_tomm20), so a marked receptor cannot re-dock until USP30 clears
it, and import capacity falls with Parkin activity and recovers with
USP30. l09_tomm20 assumed no loss of mature pores; this is the route
by which that assumption relaxes.

A core without TOMM20 is counted as no entry site. TOMM22 alone still
recognises presequences in part, so this overstates the loss. Measured
hepatocyte copies are 7.63e5 TOMM20 and 8.79e5 TOMM22 per cell (Niu et
al., PMID 35579278, rows 5794 and 9415), about 0.87 receptors per
TOMM22; the 1 U starts of l03_samm50 are not yet scaled to that.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_pink1_tom import free
from runs.contributions.l03_samm50 import core, tomm20


class ReceptorRelease(Component):
    source = (
        "Assumed 0.02/T, a 50 T (about 8 h) stay of TOMM20 on a resting "
        "site. With the 1/(U T) re-docking of l03_samm50 and 1 U of "
        "unpaired receptor, about 2% of sites wait for TOMM20 at rest. "
        "No measured human exchange rate. Sites engaged with cargo keep "
        "their receptor."
    )
    site: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    off = parameter(0.02 / T, nonnegative=True)
    release = cycle(rate=off * site,
                    per_cycle=[move(1, site, core), form(1, receptor)], publish_extent=True)


parts: tuple[Component, ...] = (
    ReceptorRelease(site=free, core=core, receptor=tomm20).named("l03_tomm20_release_from_tom_core"),
)
# Entry sites keep their policy in l03_tom_transit, unpaired TOMM20 in
# l09_tomm20. Illustrative: raise phosphorylated Parkin and compare
# TomTransit extents with and without USP30.
start: dict[Stock, Quantity] = {}
