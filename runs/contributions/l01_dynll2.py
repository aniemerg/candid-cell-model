"""Bridge paired postsynaptic GKAP units with a DLC2 dimer.

Q96FJ2, PMID 22328512 supports scaffold stabilization. PMID 24938595
in living neurons found a requirement for DLC2 dimerization and enhanced
GKAP self-association. Assume a minimal bridge between two already
trapped GKAP units. Larger variable assemblies remain unresolved.
Use the DYNLL2-only case of the shared AMBRA1 anchoring sets, each
one intact dimer. No ciliary dynein inventory participates.

Compare AMBRA1 import and SHANK1 release with matched total anchors
and varying GKAP. Each bridge retains one DYNLL set and two each of
NR2B, DLG4, GKAP and SHANK1. The actin proxy remains nondepleting.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_mark1_dlg4 import trapped
from runs.contributions.l09_dynll import sites
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GkapBridge(Component):
    source = (
        "Assume exchangeable DYNLL dimers, trapping before bridging "
        "and reversal before escape. Use 1 T unit encounters with a "
        "half factor for unordered pairs and 2 T residence as for "
        "AMBRA1. Borrow 2/T availability across competing exits."
    )
    dimer: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    join = parameter(0.5 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    stabilize = cycle(rate=join * dimer * scaffold * scaffold,
                      per_cycle=[move(1, dimer, bridge), spend(2, scaffold)])
    separate = cycle(rate=off * bridge, per_cycle=[move(1, bridge, dimer), form(2, scaffold)])


bridge = cell.stock(cytosol, "dynll2_paired_nr2b_dlg4_gkap_shank1", U)
parts: tuple[Component, ...] = (
    GkapBridge(dimer=sites, scaffold=trapped, bridge=bridge),
    Access(pool=sites).named("dynll_anchor_access"),
    Access(pool=trapped).named("trapped_gkap_access"),
)
start: dict[Stock, Quantity] = {bridge: 0 * U}
