"""P55040 GEM and O75116 ROCK2. The step behind the reported negative
effect is inhibitor binding: the RGK-family GTPase GEM binds ROCK2 and
takes it out of the competent pool. Two things change downstream at
once, because l12_rock2 gives that kinase two jobs. Less competent
ROCK2 means less smooth-type regulatory light chain phosphorylation,
and also less inhibitory MYPT1 Thr696 marking, so the myosin
phosphatase of l02_mypt1 stays active and clears what light chain was
marked. Both push the same way, toward less phosphorylated light
chain. The LIMK1 and LIMK2 activation and the GFAP marking of the same
file fall with it.

Record and reading. PMID 14701738 and PMID 16757346 are the records
for this signed edge and were not read here. The step written is the
documented RGK behavior: Gem and Rad bind Rho kinase and inhibit it,
which is why the family is described as a brake on ROCK-dependent
cytoskeletal change. Borrowed, not measured: that behavior for this
pair. Assumed: 1:1 binding, both rates, and that a bound ROCK2 does
nothing, so inhibition is occupancy rather than a changed catalytic
rate.

Not modeled: GEM's own nucleotide state and its calmodulin and
14-3-3 contacts, and its separate action on calcium channel
trafficking. The pool here is the inhibition-competent form, whatever
sets it; both omissions are unknowns and not zeros. Optional cohort,
empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_rock2 import kinase
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RgkBrake(InhibitorBinding):
    source = (
        "Records not read here; the direction is the documented RGK "
        "inhibition of Rho kinase. Assumed 1/(U T) encounter and 2 T "
        "residence, the l12_tgfb1i1 inhibitor scale, against the "
        "l12_rock2 transfers, so at unit inputs blocking and "
        "phosphorylating are comparable."
    )


# Owned here: GEM and the inhibited kinase. Competent ROCK2 keeps its
# owner, l12_rock2; it is read by that file's transfers and spent by
# its loss, and this binding is a further draw, so its one policy was
# added there. GEM carries its own policy because the binding competes
# with its loss. The inhibited state has one route out, release.
gem = cell.stock(cytosol, "inhibition_competent_gem", U)
held = cell.stock(cytosol, "gem_rock2", U)
parts: tuple[Component, ...] = (
    RgkBrake(inhibitor=gem, partner=kinase, bound=held).named("l01_gem_blocks_rock2"),
    Access(pool=gem).named("l01_competent_gem_access"),
    synthesis(gem, 0 * U / T, source=(
        "Optional GEM pulse, off by default. No Translation makes it yet. "
        "The inhibition-competent amount is unknown and not zero."
    )),
    degradation(gem, 0.05 / T, source=(
        "Borrow the 20 T free ROCK2 lifetime of l12_rock2. The only loss of "
        "GEM. A GEM holding ROCK2 is protected."
    )),
)
start: dict[Stock, Quantity] = {gem: 0 * U, held: 0 * U}
