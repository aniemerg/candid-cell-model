"""UPM-Q9NZ45. Parkin tags outer membrane CISD1 and USP30 takes the tag off.

UniProt Q9NZ45 PTM: CISD1 (mitoNEET) is ubiquitinated by PRKN during
mitophagy, which leads to its degradation, and is deubiquitinated by
USP30. PMID 25621951 (Cunningham et al. 2015, human cells): USP30
removes the Parkin-built chains from outer membrane substrates and
so opposes their clearance.

l01_cisd1 loads [2Fe-2S] onto outer membrane CISD1 sites and gave
them no exit. Here phosphorylated Parkin of l03_pink1_ub moves one
ubiquitin from charged UBE2L3 onto a loaded site. The tagged site
has two fates through shared machinery: the proteasome of
l09_turnover, or capture and cleavage by the same mitochondrial USP30
that edits RHOT1 and TOMM20, which returns the site to the loaded
pool with its ubiquitin. Untagged sites keep only the measured basal
loss.

Another component sees USP30 shared among RHOT1, TOMM20 and CISD1,
charged E2 and proteasome capacity drawn by one more client, and
loaded CISD1 fall with Parkin activity and recover with USP30. A site
that reaches the proteasome takes its cluster with it; the two iron
and two sulfide are not returned to any pool here. Apo sites are a
short-lived maturation cohort and their tagging is not resolved.
Parkin is inactive in the resting cell, so the default is unchanged
apart from the slow basal loss. Each site is untagged, tagged,
USP30-held, proteasome-bound or digested. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_cisd1 import apo, holo
from runs.contributions.l01_rhot1 import parkin_p, charged, idle, editor, ubiquitin
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_usp21 import Usp21Capture, Usp21Hydrolysis
from runs.contributions.l12_rhot2_prkn import MiroCommitment
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Cisd1Commitment(MiroCommitment):
    source = (
        "PMID 25621951, qualitative. No rate is taken from it. Borrow "
        "the RHOT2 and MFN2 Parkin transfer 1/(U² T) and the l09_erad "
        "0.5/(U T) proteasome encounter. Extraction from the membrane "
        "is implicit. One ubiquitin stands for the chain."
    )


tagged, held, bound, products = states = tuple(cell.stock(cytosol, name, U) for name in (
    "outer_membrane_cisd1_holo_ub", "usp30_cisd1_holo_ub",
    "proteasome_cisd1", "cisd1_peptide_equivalents",
))
# Measured: non-dividing primary human hepatocyte CISD1 half-lives 128.743
# and 120.873 h (Mathieson et al., PMID 29449567, row 883, gene-level).
# Mean on a 10 min per T clock, applied to untagged sites only.
loss = 0.693147 / (124.808 * 6 * T)
parts: tuple[Component, ...] = (
    Cisd1Commitment(enzyme=parkin_p, substrate=holo, donor=charged, returned=idle,
                    tagged=tagged, capacity=free, bound=bound,
                    ub=ubiquitin).named("l03_prkn_cisd1_commitment"),
    Process(bound=bound, free=free, products=products).named("l03_process_cisd1"),
    # Borrow the USP21 unit encounter, 0.5/T escape and 1/T cleavage used
    # for USP30 on TOMM20. Held keeps one site, one Ub and one enzyme.
    Usp21Capture(inhibitor=editor, partner=tagged, bound=held).named("l03_usp30_bind_cisd1"),
    Usp21Hydrolysis(occupied=held, enzyme=editor, site=holo,
                    returned=ubiquitin).named("l03_usp30_edit_cisd1"),
    Access(pool=holo).named("l03_cisd1_holo_access"),
    Access(pool=apo).named("l03_cisd1_apo_access"),
    Access(pool=tagged).named("l03_cisd1_holo_ub_access"),
    Access(pool=held).named("l03_usp30_cisd1_access"),
    degradation(holo, loss, source="Measured hepatocyte half-life, PMID 29449567 row 883."),
    degradation(apo, loss, source="Same measured half-life; apo and holo are not separated in it."),
)
# The USP30 pool keeps its policy in l09_tomm20, charged E2 in
# l03_pink1_ub. Illustrative: load a CISD1 cohort, raise phosphorylated
# Parkin and compare remaining loaded sites with and without USP30.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
