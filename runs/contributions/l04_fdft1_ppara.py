"""Add the PPARA-bound region to FDFT1 beside its sterol elements.

R-HSA-1655850. The SREBP and NF-Y route for this gene is already in
l07_fdft1 (R-HSA-2426146, PMID 9604010). PMID 20110263 (HepG2 ChIP-chip
and expression profiling with GW7647) assigned an agonist-induced
PPARalpha-binding region to FDFT1 and found its expression induced,
which the authors read as cross-talk between PPARalpha and SREBP
signaling. PMID 7685352 is the event reference for sterol-regulated
squalene synthase mRNA in HepG2 cells.

Add one PPARA element with free NCOA1 as the coactivator. Assume it
acts independently of NF-Y and SREBP occupancy, since the report does
not resolve how the two inputs combine. Its output joins the existing
induced FDFT1 message, so decay and the twofold ceiling on squalene
synthase supply stay with their owner and both inputs share that
ceiling. Borrow direction only, with no fold change.

Compare a PPARA pulse at fixed SREBP, NF-Y and FPP. Follow squalene
supply to SQLE and FPP left for GGPS1. Count one receptor per
occupied element and one NCOA1 only when coactivated. Implemented
without a run.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions import l07_fdft1 as target
from runs.contributions.l04_apoa5_ppara import ppara_message
from runs.contributions.l07_lss import SterolSupply
from runs.contributions.l07_ncoa1 import free as ncoa1

# Read the one induced message from its owner's supply response. No second declaration.
induction, = (p for p in target.parts if isinstance(p, SterolSupply))
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, message = ppara_message("fdft1", ncoa1, message=induction.message)
