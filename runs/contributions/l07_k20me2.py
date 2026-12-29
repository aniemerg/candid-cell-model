"""A single H4K20me2 contact competes with the existing two-site bridge.

Q9Y468 GO:0140005 IPI 777774 and human MBT peptide fluorescence
polarization (PMC4689580, Table 1) support dimethyl recognition. Treat
single-pocket contact as an intermediate that occupies a reader without
immediately bridging a second nucleosome. No inference that dimethylated
chromatin cannot compact. Borrow the bridge residence time and match
capture at 1 U of either methyl state. Peptide affinities do not fix
nucleosome residence times.

Assign e.g. 0.5 U of the remaining three U of H4 tails to the dimethyl
cohort, keeping the one U monomethyl cohort unchanged. Free reader,
me1 bridges and me2 contacts sum to the existing reader supply. Loss of
bridging affects the common closing flux without adding another control.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_l3mbtl1 as mono
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class DimethylContact(NucleosomeContact):
    source = "Q9Y468. Assume reversible single-site capture at 1/(U T) and release at 0.5/T."


h4k20me2 = cell.stock(nucleus, "available_h4k20me2", U)
occupied = cell.stock(nucleus, "l3mbtl1_h4k20me2", U)
start: dict[Stock, Quantity] = {h4k20me2: 0 * U, occupied: 0 * U}
contact = DimethylContact(reader=mono.reader, free=h4k20me2, bound=occupied)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=mono.reader).named("l3mbtl1_access"), contact,
)
