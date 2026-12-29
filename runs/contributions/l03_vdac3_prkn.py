"""UPM-Q9Y277. Parkin tags outer membrane VDAC3 and USP30 takes the tag off.

UniProt Q9Y277 PTM (PMID 25621951, human cells): VDAC3 is
ubiquitinated by PRKN during mitophagy, leading to its degradation,
and deubiquitinated by USP30.

l03_vdac3 supplies and retires open VDAC3 pores, which carry chloride
there and calcium in l03_vdac_ca. Here phosphorylated Parkin of
l03_pink1_ub moves one ubiquitin from charged UBE2L3 onto an open
pore. A tagged pore either goes to the proteasome of l09_turnover or
is captured by the mitochondrial USP30 that also edits RHOT1, TOMM20
and CISD1, and returns to the open pool with its ubiquitin released.
A tagged pore is counted as unavailable for transport. No measurement
of its conductance is known, so that is an assumption.

Another component sees VDAC3-dependent chloride mixing and calcium
delivery to the MCU and SERCA side fall with Parkin activity and
recover with USP30, whose capacity is shared among four clients.
Parkin is inactive at rest, so the resting cell loses pores only
through the basal loss of l03_vdac3. Each pore is open, tagged,
USP30-held, proteasome-bound or digested. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_rhot1 import parkin_p, charged, idle, editor, ubiquitin
from runs.contributions.l03_vdac3 import active
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_usp21 import Usp21Capture, Usp21Hydrolysis
from runs.contributions.l12_rhot2_prkn import MiroCommitment
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Vdac3Commitment(MiroCommitment):
    source = (
        "PMID 25621951, qualitative. No rate is taken from it. Borrow "
        "the RHOT2 and MFN2 Parkin transfer 1/(U^2 T) and the l09_erad "
        "0.5/(U T) proteasome encounter. Extraction of the barrel from "
        "the membrane is implicit. One ubiquitin stands for the chain."
    )


tagged, held, bound, products = states = tuple(cell.stock(cytosol, name, U) for name in (
    "outer_membrane_vdac3_ub", "usp30_vdac3_ub",
    "proteasome_vdac3", "vdac3_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    Vdac3Commitment(enzyme=parkin_p, substrate=active, donor=charged, returned=idle,
                    tagged=tagged, capacity=free, bound=bound,
                    ub=ubiquitin).named("l03_prkn_vdac3_commitment"),
    Process(bound=bound, free=free, products=products).named("l03_process_vdac3"),
    # USP21 unit encounter, 0.5/T escape and 1/T cleavage, as for USP30
    # on TOMM20 and CISD1. Held keeps one pore, one Ub and one enzyme.
    Usp21Capture(inhibitor=editor, partner=tagged, bound=held).named("l03_usp30_bind_vdac3"),
    Usp21Hydrolysis(occupied=held, enzyme=editor, site=active,
                    returned=ubiquitin).named("l03_usp30_edit_vdac3"),
    Access(pool=tagged).named("l03_vdac3_ub_access"),
    Access(pool=held).named("l03_usp30_vdac3_access"),
)
# Open pores keep their policy, supply and loss in l03_vdac3, USP30 its
# policy in l09_tomm20 and charged E2 in l03_pink1_ub. Illustrative:
# raise phosphorylated Parkin and compare local calcium across USP30.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
