"""R-HSA-9758088, UBXN7 binds the VCP hexamer with UFD1 and NPLOC4.
l09_ubxn7 docks UBXN7 on the neddylated CUL2:RBX1 core and says where
it stops: before p97 recruitment. This is that step, so the adaptor now
bridges the cullin ligase to the segregase instead of only sitting on
it.

The free partner that becomes limiting is the active VCP:UFD1:NPL4
motor of l09_vcp. The competing reactions that see it: the extraction of
its own ubiquitinated clients there, which is what feeds them to the
proteasome, and every other route that reads that motor, including the
ERAD delivery of l09_erad, the cytosolic aggregate sensor of l09_hsf1
and the ribosome rescue of l09_ankzf1. The UBXN7-docked core is spent in
the same step, so its own release back to free UBXN7 and neddylated
CUL2 competes with bridging.

Where the released material goes: dissociation returns both the docked
core and the motor unchanged, so nothing is consumed here; the point is
what is held, not what is made. What the bridge then does to CUL2
substrates is not assigned: no extraction of a cullin client is written,
since neither rate nor substrate is established for it, and that is a
gap rather than a zero.

Compartments: UBXN7 and the cullin core are indexed in the nucleus and
the motor in the cytosol, so this assumes the segregase reaches the
nuclear core, as this cell assumes for other shuttling complexes.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ubxn7 import held
from runs.contributions.l09_vcp import motor
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus


class SegregaseRecruitment(InhibitorBinding):
    source = (
        "R-HSA-9758088 with PMID 28115426 and PMID 18775313 as its "
        "references, as recalled and not re-read here: UBXN7 binds p97 "
        "with UFD1 and NPLOC4 through its UBX domain, which is how the "
        "same adaptor links a neddylated cullin to the segregase. No "
        "affinity or rate is reported. Borrowed: the 1/(U T) capture "
        "and 0.5/T release of the core docking in l09_ubxn7, so the "
        "two contacts of this adaptor have the same scale. Assumed: "
        "one motor per docked core, both returned on release, and the "
        "motor cannot extract while held, which is how the "
        "competition is represented."
    )


# Owned here: the bridged complex. The docked core keeps its owner
# (l09_ubxn7), where its policy is added with this change, and the
# motor keeps l09_vcp with its own supply and loss.
bridge = cell.stock(nucleus, "ubxn7_nedd8_cul2_rbx1_vcp_ufd1_npl4", U)
parts: tuple[Component, ...] = (
    SegregaseRecruitment(inhibitor=held, partner=motor,
                         bound=bridge).named("l06_ubxn7_vcp_recruitment"),
    Access(pool=bridge).named("l06_ubxn7_vcp_bridge_access"),
)
start: dict[Stock, Quantity] = {bridge: 0 * U}
