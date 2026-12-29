"""Nuclear SMURF2 tags free RUNX3 beside MDM2.

Reactome R-HSA-8952419 (release 99, nucleoplasm): SMURF1 and SMURF2
bind the PY motif of RUNX3 (Q13761) through a WW domain and attach
ubiquitin chains at lysines that are not firmly placed, possibly
K148, K186 and K192, marking it for degradation. p300 acetylation
blocks this and stabilizes RUNX3. PMID 15138260 (transfected cultured
cells, ligases overexpressed). No rate is reported.

Use the nuclear SMURF2 cohort of l04_fubp1. SMURF1 exists here only
as a cytosolic pool, so its nuclear share is unknown and not built,
which is not a claim that it is zero. The ligase captures free
nuclear RUNX3, passes one nuclear donor package that pools the chain,
and returns. Tagged RUNX3 joins the tagged stock of l09_runx3, whose
export, proteasome slot and peptides it shares with the MDM2 route.

Escape from the ligase is the reuse route: it returns RUNX3 to the
p300, NOTCH1 and beta-catenin contacts. RUNX3 held or acetylated on
p300 in l07_runx3_ep300_ccnd1 is not in the free stock, so the
reported protection by acetylation holds by construction. SMURF2 is
shared with AIMP2-directed FUBP1 tagging and leaves for cytosolic
SMAD2 in l09_smurf2_smad2. Silent without the optional SMURF2 pulse.

Compare free RUNX3, its acetylated cohort and FUBP1 tagging at equal
RUNX3 across SMURF2 and p300 supplies. Count RUNX3 and SMURF2 in the
held stock. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_fubp1 import smurf as smurf2
from runs.contributions.l09_fem1a import Recognition
from runs.contributions.l09_runx3 import client as runx3, tagged
from runs.contributions.l09_spop import nuclear_donor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class SmurfRunx3Selection(Recognition):
    source = (
        "R-HSA-8952419, PMID 15138260. Assumed. Borrow the MDM2 values "
        "of l09_runx3: capture and transfer 1/(U T) each, escape "
        "0.5/T, one RUNX3 per ligase. One donor package pools HECT "
        "loading, the chain and the unplaced acceptor lysines."
    )


held = cell.stock(nucleus, "smurf2_runx3", U)
parts: tuple[Component, ...] = (
    SmurfRunx3Selection(free=smurf2, client=runx3, complexed=held, donor=nuclear_donor,
                        tagged=tagged).named("l09_smurf2_runx3_selection"),
    Access(pool=held).named("l09_smurf2_runx3_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
