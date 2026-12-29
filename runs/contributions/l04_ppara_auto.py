"""Close the positive loop of PPARA on its own message.

R-HSA-879724. Reactome lists positive regulation of PPARA expression
by the PPARA:RXRA coactivator complex, citing PMID 19710929
(Wy14643-treated primary human and mouse hepatocytes). PMID 7981125
is the cloning and activator-response report for the human receptor
and does not bear on its promoter. Neither abstract gives a fold
change, so only direction is borrowed, on the Reactome curation.
Select free NCOA1 as the one coactivator and pool the other listed
cofactors as permissive.

Add one PPARA element on the PPARA gene, separate from the
CLOCK:BMAL1 footprint in l07_ppara and assumed independent of it.
Its output joins the existing PPARA message, so decay, translation
and the receptor's entry into the SUMO route stay with their owner.
A receptor on its own element is withheld from other targets.

The loop is bounded by the 0.001 U template and the shared productive
polymerase, not by an explicit ceiling. l07_ppara keeps receptor loss
at zero for a closed pulse, where induced receptor only accumulates.
Use its sustained 0.1/T loss when comparing the loop with and without
this element. Follow receptor partition, NCOR1 competition and PDK4
delivery. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions import l07_ppara as target
from runs.contributions.l04_apoa5_ppara import ppara_message
from runs.contributions.l07_ncoa1 import free as ncoa1

parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, message = ppara_message("ppara_gene", ncoa1, message=target.message)
