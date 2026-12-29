"""Raise available TIAM2 through a PPARA-responsive message.

R-HSA-1989768. Reactome lists positive regulation by the PPARA:RXRA
coactivator complex, citing PMID 20110263 (HepG2 PPARalpha ChIP-chip
with GW7647). That abstract does not name TIAM2, so the direction
rests on the Reactome curation and no fold change is used. Select
free NCOA1 as the one coactivator and pool the other listed cofactors
as permissive.

l01_tiam2 owns an optional effective supply that is zero by default,
so a proportional response would do nothing, and a second source is
not allowed. Add the induced contribution to that same supply: one
chain per message per T, the Translation rate at 1 U free ribosomes.
This effective term absorbs initiation, ribosome occupancy and
folding, and draws no ribosomes. The loss stays with its owner.

Induced TIAM2 joins the available pool recruited to the PAR and
CDC42-GTP scaffold, where each exchange moves one GTP onto Rac1 and
releases GDP. That recruitment evidence is neuronal (PMID 15723051),
so the effect appears only where the scaffold is present. Compare a
PPARA pulse at fixed scaffold and Rac1-GDP. Follow Rac1-GTP and GTP
use. Implemented without a run.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import protein_turnover as pt
from runs.contributions import l01_tiam2 as target
from runs.contributions.l04_apoa5_ppara import ppara_message
from runs.contributions.l07_ncoa1 import free as ncoa1


class InducedSupply(Component):
    source = (
        "Assume 1/T chains per message, matching Translation at 1 U free "
        "ribosomes. Added to the owner's baseline, which may be zero."
    )
    supply: Flow = reads_flow(U / T)
    message: Stock = reads_amount(U)
    per_message = parameter(1 / T, nonnegative=True)
    induce = control(target=supply, replace=supply.baseline + per_message * message)


supply, = (p for p in target.parts if isinstance(p, pt.Synthesis) and p.protein is target.free)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, message = ppara_message("tiam2", ncoa1)
parts += (InducedSupply(supply=supply.produce, message=message).named("l04_tiam2_induced_supply"),)
