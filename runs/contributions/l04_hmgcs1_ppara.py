"""Add the PPARA-bound region to HMGCS1 beside its sterol elements.

R-HSA-1655848. The NF-Y and paired SREBP route for this gene is
already in l07_hmgcs1_sre (R-HSA-2426150, PMID 9604010). PMID 20110263
(HepG2 ChIP-chip and expression profiling with GW7647) assigned an
agonist-induced PPARalpha-binding region to HMGCS1 and found its
expression induced, read by the authors as cross-talk between
PPARalpha and SREBP signaling. The event references PMID 12177166 and
PMID 19088433 were not consulted here.

Add one PPARA element with free NCOA1 as the coactivator. Assume it
acts independently of NF-Y and SREBP occupancy, since the report does
not resolve how the two inputs combine. Its output joins the existing
induced HMGCS1 message, so decay and the twofold ceiling on synthase
supply stay with their owner and both inputs share that ceiling.
Borrow direction only, with no fold change.

Compare a PPARA pulse at fixed SREBP, NF-Y, acetyl-CoA and
acetoacetyl-CoA. Follow HMG-CoA to HMGCR and mevalonate, and to the
competing HMGCLL1 lyase. Count one receptor per occupied element and
one NCOA1 only when coactivated. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions import l07_hmgcs1_sre as target
from runs.contributions.l04_apoa5_ppara import ppara_message
from runs.contributions.l07_lss import SterolSupply
from runs.contributions.l07_ncoa1 import free as ncoa1

# Read the one induced message from its owner's supply response. No second declaration.
induction, = (p for p in target.parts if isinstance(p, SterolSupply))
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, message = ppara_message("hmgcs1", ncoa1, message=induction.message)
