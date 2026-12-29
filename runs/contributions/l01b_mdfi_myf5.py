"""Q99750 MDFI on P13349 MYF5. The same sequestration step l01_mdfi_myog
writes for myogenin, on the other myogenic factor the record names, so
one finite MDFI pool now has two clients.

Why here. PMID 8797820 is the record for this signed edge, the report
that I-mf interacts with members of the MyoD family; it was not read
here, and the step written is the documented I-mf behavior, an
association with myogenic bHLH factors that blocks their DNA binding.
l01_mdfi_myog applies that to free myogenin and states what it leaves
out: "its action on the other myogenic factors, which have their own
pools", an unknown and not a zero. MYF5 has such a pool in l12_myf5.
This is that arm, with the inhibitor class, both rates and the MDFI
pool of l01_mdfi_myog unchanged, so myogenin and MYF5 compete for MDFI
on equal terms and neither is favored by construction.

What changes for a downstream partner. A held MYF5 is not available to
pair with E47, so fewer myf5:E47 dimers reach the H3.3-primed MYOG
footprint that l12_myf5 reads, and MYOG message supply falls. That
footprint is shared with the MyoD, SIX4 and MEF2C routes, so MDFI drawn
onto MYF5 also leaves less MDFI for myogenin, and the myogenin arm of
l07_myogenin and l01_myog_chrnd rises in its place. The split between
the two clients, not the total, is what this adds.

Assumed, as in the myogenin arm: 1:1 binding, the bound factor inert,
inhibition as occupancy rather than a changed affinity for E47, and the
block written on the free factor rather than on an assembled dimer.
MDFI's reported cytoplasmic retention of its partners is still not
modeled, since this cell keeps both factors nuclear. Both pools are
empty by default. Implemented here, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_mdfi_myog import MyogenicBlock, mdfi
from runs.contributions.l12_myf5 import free as myf5
from runs.nuclear_inventory import cell, nucleus

# Owned here: only the held state. Free MYF5 keeps its owner, l12_myf5,
# and the one policy there (myf5_monomer_access), under which this
# binding competes with E47 pairing and with the factor's own loss.
# MDFI keeps its own policy and its single loss in l01_mdfi_myog, where
# an MDFI holding a factor is protected; that now covers this state too.
held = cell.stock(nucleus, "mdfi_myf5", U)
parts: tuple[Component, ...] = (
    MyogenicBlock(inhibitor=mdfi, partner=myf5, bound=held).named("l01b_mdfi_holds_myf5"),
)
# Compare myf5:E47 dimers, MYOG message and held myogenin across MDFI
# pulses at a matched MYF5 and myogenin supply. Each held state holds
# one MDFI and one factor, counted once in each balance.
start: dict[Stock, Quantity] = {held: 0 * U}
