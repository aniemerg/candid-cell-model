"""OPR-P51955-Q99501. GAS2L1 sits on the rootletin joint until NEK2
phosphorylates it off, which is how the linker is cleared.

PMID 32289147 (Kim et al. 2020, J Cell Biol; human cells): Nek2
phosphorylates GAS2L1, and that phosphorylation together with
centrosome-linker disassembly induces centrosome disjunction. GAS2L1
is a microtubule and actin crosslinker, so the step behind the
positive edge is the removal of a crosslinker from the linker rather
than a change in NEK2 itself.

Coded here: one free GAS2L1 occupies the proximal CROCC:CEP250:CEP135
joint of l12_crocc, active NEK2 docks on the occupied joint and marks
the GAS2L1 with one ATP, and the marked crosslinker leaves while the
joint returns. The kinase is retained. The whole step reuses the
JointLinkerRelease component of l01_ccdc102b, which already expresses
exactly this order for CCDC102B on LRRC45, with its rates unchanged.

What changes downstream: a GAS2L1-occupied joint is not available for
the rootletin release that l12_crocc runs on the same pool, so
GAS2L1 delays rootletin phosphorylation and C-Nap1 priming until NEK2
has removed it, and active NEK2 docked here is not marking rootletin,
LRRC45, CCDC102B or HEC1. The joint keeps its one policy with its
owner, as does the kinase.

Assumed: one GAS2L1 per joint, the borrowed 1/(U T) encounters, 2 T
residence and unit ATP transfer, and that the marked form does not
rebind during the disassembly pulse, which that module also assumes.
The microtubule and actin ends GAS2L1 crosslinks are not attached
here, since the record concerns its removal from the linker, so its
crosslinking is unknown in this cell rather than set to zero.
Centrosome disjunction itself is not a stock. GAS2L1 is absent by
default.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ccdc102b import JointLinkerRelease
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_crocc import joint
from runs.contributions.l12_lrrc45 import atp_c, adp_c, nek2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CrosslinkerRelease(JointLinkerRelease):
    source = (
        "PMID 32289147 Nek2-mediated GAS2L1 phosphorylation with linker "
        "disassembly. Reuse the l01_ccdc102b order and rates unchanged: "
        "1/(U T) encounters, 2 T residence, unit ATP transfer and no "
        "phosphatase reset. No rate was measured for this substrate."
    )


gas2l1, occupied, docked, released = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "proximal_gas2l1", "gas2l1_crocc_anchor", "nek2_gas2l1_crocc_anchor",
        "released_phospho_gas2l1",
    ))
parts: tuple[Component, ...] = (
    Access(pool=gas2l1).named("l02_proximal_gas2l1_access"),
    Access(pool=occupied).named("l02_gas2l1_anchor_access"),
    Access(pool=docked).named("l02_nek2_gas2l1_access"),
    CrosslinkerRelease(first=joint, second=gas2l1, joint=occupied, kinase=nek2,
                       bound=docked, released=released, atp=atp_c,
                       adp=adp_c).named("l02_nek2_gas2l1_release"),
    synthesis(gas2l1, 0 * U / T, source="Conditional proximal GAS2L1 cohort. Assumed."),
    degradation(gas2l1, 0.05 / T, source="Assume a 20 T free lifetime. Not measured."),
)
# Occupied and docked each count one joint with its CROCC, CEP250 and
# CEP135 and one GAS2L1; docked also one NEK2, and the released form
# one phosphate. Vary GAS2L1 at matched NEK2 and compare released
# rootletin with the two released crosslinkers.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
