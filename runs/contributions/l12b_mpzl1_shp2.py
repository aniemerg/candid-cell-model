"""Which MPZL1-held subunit is limiting, and what does its release free?

O95297 (MPZL1, also PZR), a single-pass type I membrane cell surface
receptor involved in cell surface receptor protein tyrosine kinase
signaling (TAS from PMID 10681522) and located in focal adhesion (HDA
from PMID 21423176). The entry's references cover the ITIM work on
this protein: its cytoplasmic tail carries immunoreceptor
tyrosine-based inhibitory motifs that, once phosphorylated, recruit
the tyrosine phosphatase SHP-2, which is the only well-supported
partner this receptor has.

The limiting subunit is the phosphatase, not the receptor. SHP-2 in
this cell is one shared, allocated pool that l02_ddr1 owns and that
the vault MVP phosphotyrosine of l01_mvp and the SPRED1 pTyr420 site
of l05_spred1_shp2 already draw on. A phosphorylated ITIM here is a
third claim on it, so recruitment to this receptor is subtraction
elsewhere: the more PZR tail is phosphorylated, the less phosphatase
is available to those sites. Release is the other half, and it is not
passive. The docked phosphatase acts on the site that holds it, as it
does on the MVP site, so each round returns SHP-2 to the free pool,
returns the tail to its unphosphorylated state and puts one phosphate
back in the cytosolic pool. The receptor is therefore a reversible
sink whose depth is set by how much of its tail is marked.

The whole recruitment and release cycle is reused. The docking step is
the MvpEncounter of l01_mvp, one effective phosphotyrosine per docked
phosphatase at 1/(U T) with a 2 T dwell, and the release step is its
MvpHydrolysis, active on docking at 1/T, both unchanged by subclass, so
the three sites that compete for this phosphatase meet it on identical
terms and a revision to either step reaches all three. Nothing about
the phosphatase's own activity is altered here, which matters because
the record supports the recruitment, not a change in catalysis.

What the marking absorbs. The kinase that phosphorylates these motifs
is a Src-family kinase, which this file does not resolve: the marking
is one lumped first-order step from the unphosphorylated to the marked
tail, and what that effective rate absorbs is the identity of the
kinase, its own regulation, and the integrin or growth factor input
that would drive it. That is the obvious next step, and it would
replace one parameter in one place. Until then the marked fraction is
what a run sets by choosing that rate, which is also how the focal
adhesion context enters: the annotation places the receptor there, but
this cell has no focal adhesion compartment, so the location is stated
here and not represented.

What another component sees. Free SHP-2 falls as the tail is marked,
so the MVP substrate complex and its hydrolysis in l01_mvp and the
SPRED1 complex of l05_spred1_shp2 both see less phosphatase, and both
see it come back when the tail is dephosphorylated. Each release also
adds one phosphate to the shared cytosolic pool. Nothing downstream of
this receptor itself is claimed: the signal transduction its function
lead mentions is not resolved into a substrate, because the entry
names none.

Units and provenance. Measured: the ITIM-dependent SHP-2 recruitment
and the receptor's place in tyrosine kinase signaling (PMID 10681522,
with the entry's other ITIM references); the focal adhesion
localization (PMID 21423176). Borrowed: the 1/(U T) encounter and
0.5/T release of the l01_mvp docking step and its 1/T hydrolysis on
docking, reused by subclass; two uses per T for a shared pool from
l09_turnover; a 10 T lifetime for the free receptor cohort, the scale
this cell uses for free surface proteins. Assumed: one effective
phosphotyrosine per receptor, standing for a tail that carries two
motifs, since no occupancy was measured; a 0.2/T lumped marking rate,
chosen only so both states are populated within a pulse and meant to
be replaced by a named kinase. No affinity, copy number or
stoichiometry is taken from any source.

Illustrative comparison, not a prediction. Supply the receptor cohort
and compare free SHP-2, marked and docked tails, and the MVP and
SPRED1 complexes across marking rates of zero, the default and twice
it; zero stands for a receptor whose kinase is off and should leave
the phosphatase entirely to the other two sites. Implemented and
parse-checked only; not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_mvp import MvpEncounter, MvpHydrolysis, phosphate_c, shp2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TailMarking(Component):
    source = (
        "The Src-family kinase that marks these motifs is not resolved "
        "here. Lump it into one first-order step at an assumed 0.2/T, "
        "chosen only so both states are populated within a pulse. What "
        "that rate absorbs is the kinase's identity and regulation and "
        "the adhesion or growth factor input behind it; no ATP is "
        "charged, because no kinase is named to charge it to. The "
        "reverse direction is not put here: the docked phosphatase "
        "does it, which is the point of the recruitment."
    )
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    marking = parameter(0.2 / T, nonnegative=True)
    mark = flow(source=bare, target=marked, rate=marking * bare, publish_total=True)


class ItimDocking(MvpEncounter):
    source = (
        "The ITIM contact of this receptor, from the entry's own "
        "references, with no affinity or occupancy measured. Assume one "
        "effective phosphotyrosine per receptor, standing for a tail "
        "with two motifs, and reuse the l01_mvp encounter unchanged, "
        "1/(U T) with a 2 T dwell, so this site and the MVP and SPRED1 "
        "sites compete for the shared phosphatase on equal terms."
    )


class ItimRelease(MvpHydrolysis):
    source = (
        "Reuse the l01_mvp release unchanged: the docked phosphatase is "
        "active on docking at 1/T, water buffered. It acts on the site "
        "that holds it, so each round returns the phosphatase to the "
        "free pool, the tail to its unmarked state and one phosphate to "
        "the shared cytosolic pool. No change to the phosphatase's own "
        "activity is claimed, which is what the record supports."
    )


bare = cell.stock(cytosol, "surface_mpzl1_itim", U)
marked = cell.stock(cytosol, "mpzl1_ptyr_itim", U)
engaged = cell.stock(cytosol, "mpzl1_ptyr_itim_shp2", U)
states = (bare, marked, engaged)
parts: tuple[Component, ...] = (
    # The unmarked tail is claimed by marking and by its own loss, and the
    # docked state by the encounter's release and by the hydrolysis, so each
    # takes the one policy of this file. The shared phosphatase keeps the
    # policy l01_mvp holds over it and the phosphate pool keeps its own;
    # neither gets a second policy, supply or loss here. The marked tail has
    # one claim.
    Access(pool=bare).named("l12b_mpzl1_itim_access"),
    Access(pool=engaged).named("l12b_mpzl1_shp2_access"),
    TailMarking(bare=bare, marked=marked).named("l12b_mpzl1_tail_marking"),
    ItimDocking(first=marked, second=shp2, pair=engaged).named("l12b_mpzl1_shp2_docking"),
    ItimRelease(engaged=engaged, enzyme=shp2, vault=bare,
                pi=phosphate_c).named("l12b_mpzl1_shp2_release"),
    synthesis(bare, 0 * U / T,
              source="No MPZL1 translation in the cell yet. Optional surface cohort; zero "
                     "unless a run supplies it, so existing cases are unchanged."),
    degradation(bare, 0.1 / T,
                source="No measured MPZL1 half-life. Borrow the 10 T lifetime this cell uses "
                       "for free surface proteins. Marked and docked tails are not retired, so "
                       "the loss applies only to the unengaged cohort."),
)
# Count one receptor across the unmarked, marked and docked states, one
# phosphate on each marked and docked tail until release, and one SHP-2 in
# each docked state alongside its free pool and the MVP and SPRED1 complexes.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
