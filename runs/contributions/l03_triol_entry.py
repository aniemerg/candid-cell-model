"""RE-192010. The classical bile acid triol crosses into the matrix.

Reactome R-HSA-192010, in bile acid synthesis via 7alpha-hydroxycholesterol,
translocates 5beta-cholestan-3alpha,7alpha,12alpha-triol from the
cytosol to the mitochondrial matrix, citing PMID 12543708; the event was
read from the queue record and the paper was not.

l06_akr1d1 makes that triol in the cytosol through two NADPH-dependent
ring reductions, and the matrix CYP27A1 of l06_cyp27a1 oxidizes its side
chain toward THCA. That module read the cytosolic pool directly and said
so, assuming rapid delivery, while l06_terminal_sterol already makes the
same crossing explicit for the 27-hydroxylated tetrol and triol.

Here the crossing is explicit for the classical triol too, with the same
law and rate as those two, and CYP27A1 now reads the matrix pool.

Another component sees the two compartments move in opposite directions:
what enters the matrix leaves the cytosolic pool that both AKR routes
and the other ring reductions of l06_akr1d1 draw on and feed, so a slow
crossing lets the cytosolic triol accumulate while matrix THCA
formation, the FDX1 and NADPH demand of l06_cyp27a1 and the choloyl
supply downstream all fall. Nothing carries it back.

The transport machinery is unresolved here, as l06_terminal_sterol
records for its own cargo: net entry only, no carrier counted, and no
charge or nucleotide cost. The sterol starts empty, so the default cell
is unchanged. One sterol leaves the cytosol per sterol delivered.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_akr1d1 import triol as cytosolic
from runs.contributions.l06_cyp27a1 import triol as inside
from runs.contributions.l06_terminal_sterol import SterolHandoff


class ClassicalTriolEntry(SterolHandoff):
    source = (
        "Reactome R-HSA-192010 for the crossing; no rate is given "
        "there. Borrow the 1/T net entry of l06_terminal_sterol, which "
        "matches the CYP27A1 turnover scale, so the classical and "
        "terminal sterols cross alike. Net entry only, under matrix "
        "trapping by the side-chain oxidation."
    )


parts: tuple[Component, ...] = (
    ClassicalTriolEntry(cyt=cytosolic, local=inside).named("l03b_classical_triol_entry"),
)
# Both pools keep their declarations and starts with their owners in
# l06_akr1d1 and l06_cyp27a1. Illustrative: pulse the cytosolic triol
# and compare matrix THCA with the entry rate at its value and lower.
start: dict[Stock, Quantity] = {}
