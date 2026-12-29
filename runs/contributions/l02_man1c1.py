"""Q9NR34 MAN1C1, Golgi alpha1,2-mannosidase IC. A second way from
Man9 to MGAT1 that keeps the middle-branch mannose until last.

Measured, qualitative (PMID 10915796, catalytic domain expressed in
Pichia, labeled Man9GlcNAc): sequential removal of alpha1,2 mannoses
gives Man6 and a small amount of Man5. The terminal middle-branch
residue, the one MAN1B1 removes to make Man8B, is cut last. Calcium
dependent. Full-length enzyme localizes to the Golgi. Expression is
tissue specific and differs from IA and IB.

Offer Golgi Man9 on the folded loop and SERPINA1 cohorts to MAN1C1
beside the MAN1B1 B-arm cut. Three committed cuts leave a Man6 that
still carries the middle-branch mannose and is not an MGAT1
acceptor. A slow fourth cut yields the shared Man5. More MAN1C1
therefore diverts Man9 from Man8B and holds cargo short of MGAT1.

Supply is conditional at zero. Hepatocytes hold 7.47e3 total copies
per cell (PMID 35579278, estimated median of 3), about one ninth of
MAN1A2's 65500 in the same table. That ratio is a total-protein
comparison to try against MAN1A2 input, not an active Golgi amount.
Count four mannoses per Man5 made here, three at the Man6 stage.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l11_lman1_aat as aat
from runs.contributions.l02_loop_export import golgi_stock, golgi_sugar, m5, nine
from runs.contributions.l02_man1a2 import MannosidaseIB
from runs.contributions.l02_man1b1 import MannoseCut
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import degradation, synthesis


class MannosidaseIC(MannosidaseIB):
    source = (
        "Borrow MAN1A2 committed rebinding: capture and three cuts of "
        "0.75 T each at unit enzyme, enzyme returned with the third. "
        "Here the substrate is Man9 and the product the Man6 isomer "
        "retaining the middle-branch mannose (PMID 10915796). Fields "
        "named seven and six hold enzyme-bound Man8 and Man7. No rate "
        "was measured on protein-bound glycan. Buffer calcium, water."
    )


class MiddleBranchCut(MannoseCut):
    source = (
        "PMID 10915796 reports only a small amount of Man5. Assume a "
        "catalytic, uncommitted cut tenfold slower than a unit "
        "MAN1B1 hydrolysis. Completion of this isomer by MAN1B1, "
        "MAN1A1 or MAN1A2 is unmeasured and left out."
    )


active = golgi_stock("active_man1c1")
parts: tuple[Component, ...] = (
    Access(pool=active).named("l02_man1c1_available"),
    synthesis(active, 0 * U / T, source="Conditional, tissue-specific Golgi MAN1C1 supply."),
    degradation(active, 0.05 / T, source="Borrow MAN1A1 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
for name, before, after in (("loop", nine, m5), ("serpina1", aat.nine, aat.five)):
    prefix = "man1c1_" + name
    held, m8, m7, m6 = states = tuple(
        golgi_stock(prefix + s) for s in ("_m9", "_m8", "_m7", "_m6_middle_branch"))
    parts += (
        MannosidaseIC(enzyme=active, substrate=before, held=held, seven=m8, six=m7,
                      product=m6, mannose=golgi_sugar).named("l02_" + prefix),
        MiddleBranchCut(enzyme=active, substrate=m6, product=after, mannose=golgi_sugar,
                        activity=0.1 / (U * T)).named("l02_" + prefix + "_last"),
    )
    start.update({s: 0 * U for s in states})
# Vary MAN1C1 at fixed MAN1B1 and MAN1A1 and compare Man8B made, the
# Man6 backlog and MGAT1 priming. Each enzyme-bound intermediate
# counts one MAN1C1 and one cargo. Free Man6 holds no enzyme.
