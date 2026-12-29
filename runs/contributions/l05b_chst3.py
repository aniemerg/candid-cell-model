"""R-HSA-2018682. The event names two sulfotransferases for position 6
of chondroitin GalNAc; this cell had one. CHST3 is the other.

l01_chst7 holds the unmodified Golgi GalNAc sites, the 6-O-sulfated
product and the CHST7 transfer between them, borrowing the l02_gal3st1
sulfation component and its PAPS accounting. The reaction claimed here
is the same chemistry by CHST3, chondroitin 6-O-sulfotransferase 1,
which Reactome lists beside CHST7 for this step (its references include
PMID 9883891 for the chondroitin 6-sulfotransferase and PMID 10781596,
the paper l01_chst7 already cites for CHST7). Two enzymes, one acceptor
pool, one donor pool, and no second product pool: the sulfate ends up on
the same sites, which is what the molecule requires.

What limits the step. Both inputs, and both are contested. The
unmodified GalNAc sites are now drawn on by two transferases, which is
why that pool carries an allocation policy in its owner's file; the
competing reaction that sees the change is the CHST7 transfer itself,
which gets fewer sites when CHST3 is present. The donor is the Golgi
PAPS pool l02_gal3st1 owns, under its existing sulfate access rule,
shared with the GAL3ST1 lipid and protein sulfation routes and every
other transferase in this cell, so a PAPS shortfall stops both branches
together. One PAPS becomes one PAP per sulfate transferred, counted at
sites rather than chains, as there.

How that affects the next use of the product. The 6-O-sulfated end is
not the 4-O-sulfated one: position matters downstream, and this cell
keeps the two apart. The Golgi 6-O-sulfated sites here are also kept
separate from the lysosomal GalNAc-6S chain ends that GALNS acts on in
l09_galns, as l01_chst7 states, so nothing here implies delivery from
the Golgi to that pool.

Assumed. Everything quantitative, by reuse: the borrowed 1/(U U T)
low-load transfer of l02_gal3st1, with no measured affinity for either
enzyme carried here, and a 1 U reference abundance held by a balanced
supply and loss, matched to the CHST7 cohort so neither enzyme is given
an unearned advantage. The division of this activity between CHST3 and
CHST7 in a real cell is not claimed, and the proteoglycan cores the
event lists as substrates (decorin, biglycan, versican and the rest)
are not resolved: sites are counted, not chains or carriers.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_chst7 import sites, sulfated
from runs.contributions.l02_gal3st1 import Sulfation, pap, paps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChondroitinSixSulfation(Sulfation):
    source = (
        "R-HSA-2018682 with PMID 9883891 and PMID 10781596: CHST3 and "
        "CHST7 both transfer sulfate from PAPS to position 6 of GalNAc on "
        "chondroitin chains in the Golgi. The l02_gal3st1 sulfation "
        "component is reused unchanged, as l01_chst7 reuses it for CHST7, "
        "including its illustrative 1/(U U T) low-load transfer and one "
        "PAPS to PAP per sulfate. Assumed: that the borrowed rate applies "
        "to this enzyme too, with no inference of equal measured "
        "affinities between the two; the enzyme is read and retained, so "
        "no enzyme-acceptor complex is counted. GlcNAc acceptors stay "
        "outside this comparison, as there."
    )


# Declared and owned here: only the CHST3 cohort, with its one supply and
# one loss. The acceptor sites and the sulfated product keep their owner
# (l01_chst7, whose file now carries the one policy for the two
# components drawing on the sites), and the donor and spent nucleotide
# l02_gal3st1 with its existing sulfate access rule.
active = cell.stock(cytosol, "golgi_active_chst3", U)
parts: tuple[Component, ...] = (
    ChondroitinSixSulfation(active=active, donor=paps, spent=pap, acceptor=sites,
                            product=sulfated).named("l05b_chst3_chondroitin_6s"),
    synthesis(active, 0.05 * U / T, source=(
        "Unknown, not zero: no abundance for this enzyme was supplied. A "
        "Golgi delivery balancing the 1 U reference against the loss "
        "below, matched to the CHST7 cohort in l01_chst7."
    )),
    degradation(active, 0.05 / T, source="Assume the same effective 20 T lifetime as CHST7."),
)
# Reference abundance, not a measurement. Supply unmodified GalNAc sites
# and compare CHST3 present or absent at fixed PAPS: each sulfate still
# costs one PAPS, so what the comparison shows is how two transferases
# share one acceptor pool and draw down one donor together, not extra
# capacity for the same sites.
start: dict[Stock, Quantity] = {active: 1 * U}
