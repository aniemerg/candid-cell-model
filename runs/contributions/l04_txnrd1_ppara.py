"""Raise thioredoxin reductase delivery through a PPARA-responsive message.

R-HSA-1989752. Reactome lists positive regulation by the PPARA:RXRA
coactivator complex, citing PMID 19710929 (Wy14643-treated primary
human and mouse hepatocytes). That abstract does not name TXNRD1, so
the direction rests on the Reactome curation and no fold change is
used. Select free NCOA1 as the one coactivator and pool the other
listed cofactors as permissive.

l05_txnrd1 owns one effective supply of assembled FAD-loaded dimer.
Scale that supply with induced message and add no second source.
The twofold ceiling and 0.001 U midpoint are borrowed from the NQO1
response and assumed. The effective supply still absorbs translation,
selenocysteine insertion, FAD loading and dimer assembly, so two
chains per dimer are implicit.

More dimer speeds thioredoxin reduction, spending one NADPH per
turnover, and supports the ADP-selective reductase that draws on
reduced thioredoxin. Compare a PPARA pulse at fixed thioredoxin and
NADPH. Follow reduced thioredoxin, dADP and NADPH left for HMGCR and
other users. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock
from runs import protein_turnover as pt
from runs.contributions import l05_txnrd1 as target
from runs.contributions.l04_apoa5_ppara import ppara_message
from runs.contributions.l07_chd6 import NqoSupply
from runs.contributions.l07_ncoa1 import free as ncoa1


class ReductaseResponse(NqoSupply):
    source = "Borrow the NQO1 0.001 U half-response and doubling limit for effective dimer delivery."


supply, = (p for p in target.parts if isinstance(p, pt.Synthesis) and p.protein is target.dimer)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, message = ppara_message("txnrd1", ncoa1)
parts += (ReductaseResponse(supply=supply.produce, message=message).named("l04_txnrd1_induction"),)
