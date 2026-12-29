"""R-HSA-9009308. STUB1 tags cytosolic RUNX2, a third route on one pool.

PMID 18541707 (Li et al. 2008, abstract read, primary calvarial cells and
preosteoblasts): depleting CHIP, that is STUB1, stabilizes Runx2, raises
Runx2-driven transcription and promotes osteoblast differentiation, while
overexpressing it degrades Runx2, blocks that differentiation and favours
adipogenesis; the paper notes that other Runx2 ligases such as SMURF1 and
WWP1 stay level or rise during differentiation, which is why CHIP is the
one it holds responsible for the commitment step.

The cell had two routes on the eligible cytosolic RUNX2 of l09_wwp1: the
WWP1 and HIVEP3 chain in that file, and the nuclear SCF-SKP2 route of
l09_runx2_skp2, which takes RUNX2 across through its own exchange and is
gated by AMPK and glucose. SMURF1 holds the pool's policy. STUB1 was
absent from this client even though l02_dnaja2 keeps it busy with CFTR
triage, POLB and AQP2 and l09_stub1_smad3, l09_stub1_pten, l09_stub1_erbb2
add their own clients.

Here active STUB1 docks one cytosolic RUNX2, spends one charged ubiquitin
package from the shared cytosolic pool of l09_fem1a, and releases the
tagged factor into the tagged_runx2 pool of l09_wwp1, so delivery to the
proteasome and processing stay with that one owner and both routes queue
for the same slots.

How the amount available changes, and to whom. The factor itself: every
RUNX2 that STUB1 takes is one that does not reach the nucleus through the
l09_runx2_skp2 exchange, so the OSE2 elements of l04_smad6_runx2, the SP7,
SMAD1, RB1, HEY1 and HAND2 contacts and the BGLAP promoter all see less.
Against that, the WWP1 route loses substrate too, so a CHIP load partly
substitutes for it rather than adding to the total. Upstream, free STUB1
is split with its other clients, so a RUNX2 load slows SMAD3, PTEN and
ERBB2 tagging, and the donor packages are shared with every cytosolic
ligase here.

Released partners: STUB1 returns at transfer, as in l09_stub1_smad3, and
is protected from its free-pool loss while docked; the package is spent and
its ubiquitin goes with the tagged factor into the shared queue.

STUB1 and RUNX2 both start at zero, so the default cell is unchanged.
Compare nuclear RUNX2, OSE2 occupancy and WWP1 output as STUB1 varies at a
fixed RUNX2 pulse. Count a docked complex as one factor and one ligase.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_dnaja2 import ligase
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_wwp1 import client, tagged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChipRunxTwo(Recognition):
    source = (
        "R-HSA-9009308 and PMID 18541707 for the ligase and the direction; "
        "the paper gives levels and differentiation outcomes, no rate. "
        "Reuse the l09_fem1a recognition scheme exactly as l09_stub1_smad3 "
        "does for the other CHIP client: 1 T docking at unit STUB1, 2 T "
        "escape returning both partners, and one package per factor at "
        "1/(U T), with chain length pooled into that coefficient. The "
        "chaperone dependence of CHIP recognition is absorbed in docking, "
        "and no lysine is assigned. Equal docking for RUNX2 and SMAD3 is "
        "an assumption."
    )


held = cell.stock(cytosol, "stub1_runx2", U)
# Eligible RUNX2 keeps its policy in l09_smurf1, free STUB1 and the packages
# theirs in l02_dnaja2 and l09_fem1a, and the tagged pool its delivery and
# processing in l09_wwp1. Only the docked complex is declared here.
parts: tuple[Component, ...] = (
    ChipRunxTwo(free=ligase, client=client, complexed=held, donor=donor,
                tagged=tagged).named("l09_stub1_runx2"),
    Access(pool=held).named("l09_stub1_runx2_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
