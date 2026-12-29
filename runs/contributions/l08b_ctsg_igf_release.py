"""R-HSA-381500. Cathepsin G cuts the ternary complex loose.

l01_igfals assembles the serum ternary complex, one IGF1 on one IGFBP3
with one acid-labile subunit, and ends its own docstring with "Stop
before proteolysis". This record is that proteolysis: cathepsin G
cleaving IGF:IGFBP3:ALS. Both halves were already here and unjoined, the
complex in l01_igfals and the pericellular active cathepsin G of
l09_ctsg, which until now only cut plasma fibronectin.

What limits the step. Two things. The protease: active CTSG outside the
cell, which l09_ctsg owns together with its supply and loss, and which
also cuts the shared mobile fibronectin pool there, so the two substrates
compete for one enzyme. And the complex itself, which exists only while
IGFBP3 has loaded an IGF1 and recruited ALS, so the IGFBP5 competition
for the same acid-labile subunit in l01_igfbp5 sets how much substrate
there is. The ternary complex is now drawn by this cleavage as well as
by whatever the pairing in l01_igfals undoes, so it gets one allocation
policy, added at its declaration there.

How it affects the next use of the product. The point of the ternary
complex is that it holds the hormone: an IGF1 in it is not available to a
receptor. Cleaving it returns one IGF1 to the released pool of
l11_syt10, which is the pool IGFBP3 loads from in l01_igfals and the one
its comparison reads for receptor binding, so proteolysis is what makes
sequestered hormone available again and it feeds straight back into
re-binding. Whether the freed IGF1 is captured again or reaches a
receptor is then a competition between the loading step and whatever
reads the free pool, which is exactly the comparison l01_igfals sets up
and could not run while the complex was a dead end.

Material. One ternary complex gives one IGF1 and one cleaved remainder,
kept as its own ledger entry holding the cut IGFBP3 and the acid-labile
subunit together. They are not separated and the subunit is not returned
to the free ALS pool: whether it survives the cut intact is not resolved
here, and returning it would quietly recycle a partner that l01_igfbp5
and l01_igfals compete for. That is an unknown held as a ledger rather
than a zero. The protease is read and retained, as a protease should be.

Evidence by kind. Measured: PMID 10512690, the record's reference, for
cathepsin G acting on the IGF binding protein complex. Only the identity
of the step is taken from it. Borrowed: the rate. One cleavage per T per
unit enzyme at unit substrate is the unit-input scale these files use,
and the 1 U substrate midpoint is the same convention; the cathepsin G
fibronectin cut in l09_ctsg borrows its own rate from MMP13 in the same
way. Assumed: a single irreversible cut with no enzyme-substrate
intermediate, unlike the fibronectin route, which holds one; no
measurement here distinguishes them, and the intermediate matters only
when the enzyme is saturated. Unknown, not zero: no kcat, Km or cleavage
site is converted, and the hepatocyte IGFALS abundance in the packet,
1.46e5 copies per cell, is not mapped to a serum supply, as l01_igfals
already says of it.

Silent by default: the complex and the protease both start empty.
Compare released IGF1, the binary and ternary complexes and the
fibronectin cut at matched IGFBP3 as active CTSG varies, including zero,
and against a loaded fibronectin pool to show the competition for the
enzyme. Count IGF1 across free, binary, ternary and the cleaved
remainder. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_igfals import ternary
from runs.contributions.l09_ctsg import active as protease
from runs.contributions.l11_syt10 import released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TernaryCleavage(Component):
    source = (
        "R-HSA-381500 with PMID 10512690 for cathepsin G acting on the "
        "IGF binding protein complex. One cut per T per unit enzyme at "
        "saturating substrate with a 1 U midpoint, the unit-input "
        "convention of these files; no kcat or Km is converted. A single "
        "irreversible cut with no enzyme-substrate intermediate, unlike "
        "the fibronectin route of l09_ctsg. The protease is read and "
        "retained. One IGF1 released per complex, with the cut IGFBP3 "
        "and the acid-labile subunit kept together as one remainder and "
        "neither returned to its free pool."
    )
    enzyme: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    hormone: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    cut = cycle(
        rate=turnover * enzyme * complex_ / (half + complex_),
        per_cycle=[spend(1, complex_), form(1, hormone), form(1, remainder)],
        publish_extent=True,
    )


# One new stock, the cut remainder. It starts empty and nothing draws it,
# so it needs no policy: it is a ledger for material that is not returned.
remainder = cell.stock(cytosol, "outside_cleaved_igfbp3_als", U)
parts: tuple[Component, ...] = (
    TernaryCleavage(enzyme=protease, complex_=ternary, hormone=released,
                    remainder=remainder).named("l08b_ctsg_ternary_cleavage"),
)
start: dict[Stock, Quantity] = {remainder: 0 * U}
