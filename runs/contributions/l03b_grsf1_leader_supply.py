"""UPB-Q12849-Q7L0Y3: GRSF1 and TRMT10C on one substrate.

The UniProt record pairs GRSF1 Q12849 with TRMT10C Q7L0Y3 under
assembly, citing PMID 23473034 (Jourdain et al. 2013, Cell Metab,
GRSF1 in mitochondrial RNA granules; recalled with the queue
record, not re-read in this session). What that work supports is
co-residence in RNA granules with the RNase P subunits and a
processing consequence when GRSF1 is lost, not a fixed binary
complex. So this module adds no GRSF1-TRMT10C binding step and no
occupancy sink for either protein. It connects them the way the
evidence does: the TRMT10C-containing reader cuts the light strand
transcript, and the non-coding piece it releases is what GRSF1
then has to open.

l03_light_glu already releases the upstream leader of the light
strand transcript (released_glu_leader) using the reader platform
and PRORP of l03_prorp, and that leader was a terminal product
with no consumer. l03_grsf1 already captures a folded G-rich
non-coding cohort (g4_noncoding_rna), opens it and hands it to the
SUV3/PNPase degradosome, but that cohort had no producer and could
only sit at its starting zero. This is the missing link between
them: the released light strand leader is the non-coding, G-rich
species of that pathway.

Consequence for another component. Reader platform or PRORP supply
now sets how fast leader appears, so it sets GRSF1's substrate
load; GRSF1 capture withdraws free GRSF1 that l03_grsf1_nd6 also
draws for ND6 residence, and each delivered particle reserves one
degradosome, which l03_matrix_decay shares with unprotected
templates. Losing either protein therefore moves a different
downstream quantity: less TRMT10C leaves the leader unmade, while
less GRSF1 leaves it made but unopened.

Implemented and not executed: no run supports these amounts.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_grsf1 import folded
from runs.contributions.l03_light_glu import leader


class LeaderCommitment(Component):
    """The released leader becomes the folded G-rich cohort.

    One RNA equivalent moves per event, with no protein consumed
    and no nucleotide or ATP cost: folding is not catalysed here.
    """

    source = (
        "PMID 23473034 for the substrate identity, direction only. "
        "Assumed rate: 0.5/T, a 2 T mean residence between release "
        "and presentation as a folded G-quadruplex particle, "
        "borrowed from the 1/T opening and 1/(U T) capture steps of "
        "l03_grsf1 so folding is not the slowest step there. No "
        "measured folding rate, no quadruplex count per leader, and "
        "no competing nuclease attack on the free leader is modelled: "
        "a leader cleared without GRSF1 would need its own route."
    )
    leader: Stock = reads_amount(U)
    cohort: Stock = reads_amount(U)
    commitment = parameter(0.5 / T, nonnegative=True)
    fold = flow(source=leader, target=cohort, rate=commitment * leader, publish_total=True)


# Both pools are declared, started and otherwise owned elsewhere:
# released_glu_leader by l03_light_glu, g4_noncoding_rna by
# l03_grsf1. This module declares no stock and sets no start.
commit = LeaderCommitment(leader=leader, cohort=folded).named("l03b_light_leader_g4_commitment")
parts: tuple[Component, ...] = (commit,)
start: dict[Stock, Quantity] = {}
# Illustrative comparison once execution returns: at a fixed light
# strand transcript input, compare commitment 0 with the reference
# to separate leader accumulation from degradosome occupancy, and
# vary free GRSF1 to see the same leader load split between this
# route and ND6 residence.
