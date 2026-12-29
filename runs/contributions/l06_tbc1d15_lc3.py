"""Q8TC07 TBC1D15. FIS1-docked GAP bridges to LC3 on the isolation membrane.

PMID 24569479 (Yamano et al. 2014, eLife; Parkin-mediated mitophagy
in cultured cells): TBC1D15 associates with mitochondria through Fis1
and with the isolation membrane through LC3/GABARAP family members,
and it inhibits Rab7 activity so that autophagosome morphogenesis is
constrained to the cargo. TBC1D15 and TBC1D17 regulate Rab7 at the
interface between mitochondria and isolation membranes. The two
UniProt entry references (PMIDs 26824392, 33536340) do not mention
TBC1D15 in their abstracts and are not used.

l11_tbc1d15 owns free TBC1D15, its FIS1 docking and the contact reset
of RAB7A-GTP, and l09_anxa6 adds annexin A6 recruitment. The LC3 side
was missing. One FIS1-docked TBC1D15 takes one open LC3-PE carrier
(l09_phagophore rim) into a bridged state. No second TBC1D15 stock or
supply is added.

Second step, RAB7A: the bridged GAP keeps resetting RAB7A-GTP (l08_mcc)
with one phosphate per event, at the docked rate. Because a bridged
GAP cannot leave FIS1 until the carrier lets go, more of the GAP stays
docked and active when isolation membranes are present, so RAB7A-GTP
for RILP, PDZD8 and the other readers falls further. Second step,
carrier: a bridged open carrier is not available to ESCRT-III closure
until released. That hold is an assumed reading of "constrained to the
cargo" and is not measured as a delay.

Conditional on FIS1 sites and on open LC3-PE carriers, both zero by
default. Parkin is not an explicit gate. TBC1D17 pairing is left out.
Compare RAB7A-GTP and closed carriers at matched FIS1 and TBC1D15
across the phagophore pulse. The bridge counts one FIS1 site, one
TBC1D15 and one carrier.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_phagophore import rim
from runs.contributions.l11_tbc1d15 import gdp, gtp, local, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IsolationMembraneBridge(Component):
    source = (
        "PMID 24569479 for LC3/GABARAP binding and Rab7 inhibition at "
        "the mitochondrion to isolation membrane interface. No rate "
        "measured. Assumed: one accessible LC3 site per open carrier, "
        "1/(U T) capture and 2 T residence as l11_oatl1 uses for a GAP "
        "on LC3-PE, and the 0.5/(U T) docked activity of l11_tbc1d15 "
        "unchanged in the bridge. The RAB7A-GTP policy stays with "
        "l11_tbc1d15. Water buffered."
    )
    docked: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    bridged: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    bridge = cycle(rate=binding * docked * carrier,
                   per_cycle=[spend(1, docked), spend(1, carrier), form(1, bridged)], publish_extent=True)
    part = cycle(rate=release * bridged,
                 per_cycle=[spend(1, bridged), form(1, docked), form(1, carrier)])
    reset = cycle(rate=activity * bridged * loaded,
                  per_cycle=[move(1, loaded, spent), form(1, pi)], publish_extent=True)


bridged = cell.stock(cytosol, "fis1_tbc1d15_open_lc3_pe_carrier", U)
parts: tuple[Component, ...] = (
    IsolationMembraneBridge(docked=local, carrier=rim, bridged=bridged, loaded=gtp, spent=gdp,
                            pi=phosphate_c).named("l06_tbc1d15_lc3_bridge"),
)
start: dict[Stock, Quantity] = {bridged: 0 * U}
