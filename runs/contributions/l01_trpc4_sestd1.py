"""Q9UBN4 TRPC4 and Q86VW0 SESTD1. Vary available SESTD1 and compare
calcium and sodium entry through TRPC4, the PLC delta1 substrate that
follows, and the docked SESTD1 left for the TRPC5 route of l09_sestd1,
which draws on the same scaffold.

PMID 20164195 (Miehe 2010, J Biol Chem 285:12426; binding assays and
cultured cells): SESTD1 binds the calmodulin- and IP3-receptor-binding
region shared by TRPC4 and TRPC5, binds lipids in a calcium-sensitive
way, and its knockdown reduces receptor-mediated TRPC5 activation.
l09_sestd1 took the TRPC5 branch and said so, calling its own Gi2 route
a family-level extrapolation from l08_trpc4. The TRPC4 branch, the one
the paper's binding data cover directly, was left out. It is added here.

Demonstrated: the shared binding region and the loss of receptor-driven
activation without SESTD1. Assumed: that a docked SESTD1 raises TRPC4
conduction, the size of that rise, and 1:1 occupancy of a tetramer.
The assisted channels are moved out of the plain surface pool, so the
total surface TRPC4 is unchanged and the two cohorts share one bath,
one cytosolic calcium pool and one sodium pool. A SESTD1 held on a
TRPC4 tetramer is not available to TRPC5, which is how more TRPC4
lowers the TRPC5 route at fixed scaffold.

While assisted, a channel is outside the surface pool, so it is also
outside the loss of l08_trpc4 and the spectrin retrieval of
l12b_trpc4_sptan1; it rejoins both on release. Empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_trpc4 import (
    ReceptorOperatedEntry, active, bath, calcium, gi2, pip2, plcd1, sodium_in, sodium_out,
)
from runs.contributions.l09_sestd1 import bound
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScaffoldedChannel(SkaPairing):
    source = (
        "PMID 20164195 gives the binding region, no affinity. "
        "Assumed 1:1 docking of one lipid-loaded SESTD1 on one "
        "surface tetramer at the l01_ska2 scale, 1/(U T) encounter "
        "and 2 T residence, which matches the 1/(U T) capture and "
        "0.5/T release l09_sestd1 uses for the lipid itself."
    )


class AssistedEntry(ReceptorOperatedEntry):
    source = (
        "Reuse the l08_trpc4 route for the assisted cohort: same "
        "Gi2 and PLC delta1 occupancy proxies, same unit midpoints, "
        "same ion pools. Assumed twofold permeability, set at the "
        "call below, for the SESTD1-dependent part of receptor-"
        "operated activation. No measured fold change is "
        "transferred, and the factor absorbs whatever mix of open "
        "probability and surface residence the knockdown reflects."
    )


# Owned here: the SESTD1-assisted TRPC4 cohort. Surface TRPC4 keeps its
# owner and its policy (surface_trpc4_access in l08_trpc4), under which
# this capture competes with loss and spectrin retrieval. Lipid-loaded
# SESTD1 keeps its owner, l09_sestd1; it gained a second consumer here,
# so its one policy was added there. The ion pools, Gi2, PLC delta1 and
# PIP2 keep their owners and are read as the owner reads them.
assisted = cell.stock(cytosol, "sestd1_pip2_trpc4_tetramer", U)
parts: tuple[Component, ...] = (
    ScaffoldedChannel(first=bound, second=active, pair=assisted).named("l01_sestd1_docks_trpc4"),
    AssistedEntry(channels=assisted, signal=gi2, plc=plcd1, lipid=pip2, ci=calcium, co=bath,
                  ni=sodium_in, no=sodium_out,
                  permeability=1 / (U * T)).named("l01_sestd1_assisted_trpc4_entry"),
    Access(pool=assisted).named("l01_sestd1_trpc4_access"),
)
start: dict[Stock, Quantity] = {assisted: 0 * U}
