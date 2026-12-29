"""NPAS4 pairs with BMAL1, competing with CLOCK and with ARNT2.

Reactome R-HSA-9634846 (release 99, nucleoplasm): NPAS4 binds ARNTL
(BMAL1). Ooe et al. 2004 (Mol Cell Biol 24:608, PMID 14701734)
identifies NXF, which is NPAS4, as a basic helix-loop-helix-PAS
factor with a Sim2-competitive, positive regulatory role in drebrin
gene expression. The abstract establishes the factor and its
family, not this particular partner: that NPAS4 pairs with ARNTL is
Reactome's annotation, and no affinity, stoichiometry or rate is
given anywhere here.

Reused stocks, nothing new. NPAS4 is the translated pool of
l06_npas4, made from the message that the REST-repressible element of
l07_rest_npas4 templates and that miR-224 can capture; it also pairs
with ARNT2 at BDNF promoter I in l04_npas4_bdnf, and its one policy
sits with its owner. Free ARNTL is the pool of l07_arntl, with its
one policy there, which CLOCK pairing, the RORE route and the clock
import and exchange steps draw on.

Model. One NPAS4 takes one free ARNTL into a reversible pair and
both return on release. No promoter is given to this pair: its
targets are not resolved here, so it acts as a sink that both sides
feel.

Which partner limits, and what sees it. NPAS4 arrives only through
its own element and starts absent, so it limits whenever it is
present at all, and free ARNTL limits once NPAS4 exceeds it. The
competition runs both ways. On the NPAS4 side, every BMAL1 pair is
one NPAS4 that is not making the ARNT2 heterodimer of
l04_npas4_bdnf, so BDNF promoter I occupancy and the shared BDNF
transcript fall: an activity-induced factor divides between a
neuronal target gene and the clock. On the ARNTL side, every pair is
one BMAL1 that is not making the CLOCK:BMAL1 heterodimer, so the
clock's own assembly, its import and the exchange steps of
l07_clock_exchange see less, and the RORE route of l07_arntl keeps
more. Count each pair once in NPAS4 and ARNTL totals.

Assumed. A 1:1 pair with the 1/(U T) contact and 2 T residence used
for other nuclear pairs. Sim2, the competitor the paper names, and
the drebrin gene have no stocks here, so that measured competition
is not represented: unknown, not zero. ARNT and ARNT2 also pair with
other bHLH-PAS factors not resolved in this cell. Implemented
without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_npas4 import protein as npas4
from runs.contributions.l07_arntl import arntl
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.nuclear_inventory import cell, nucleus


class Npas4BmalPairing(NucleosomeContact):
    source = (
        "R-HSA-9634846 pairs NPAS4 with ARNTL; PMID 14701734 identifies "
        "NPAS4 as a bHLH-PAS factor. Assume a 1:1 pair, 1/(U T) contact "
        "and 2 T residence, as for other nuclear pairs. The partner "
        "choice is Reactome's and the rates are not measured."
    )


pair = cell.stock(nucleus, "npas4_arntl", U)
# Translated NPAS4 keeps its one policy in l06_npas4 and free ARNTL
# its own in l07_arntl. The pair is drawn only by its own release.
parts: tuple[Component, ...] = (
    Npas4BmalPairing(reader=npas4, free=arntl, bound=pair).named("l04_npas4_arntl_pairing"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
