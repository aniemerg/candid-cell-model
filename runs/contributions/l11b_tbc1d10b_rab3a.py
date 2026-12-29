"""TBC1D10B resets RAB3A on the vesicle before it docks, so dense-core
docking and rabphilin capture both fall as the GAP rises.

UniProtKB 2026_04 lists TBC1D10B Q4KMP7 acting on RAB3A P20336 in the
regulation of GTPase activity, with PMID 16923811 and PMID 19077034. Both
proteins are in this cell and the activity between them was not. l11_rab3a
holds the GTP-loaded dense-core cohort `dense_core_rab3a_gtp`, its RPH3A
capture and its slow intrinsic reset at 0.05/T; l11_rab3gap1 loads that
cohort with RAB3GEP and converts it to a docked vesicle through the
RAB3GAP1:RAB3GAP2 GAP; and l11_tbc1d10b supplies the TBC1D10B pool, used
there as a RAB35 GAP on a GO row that, as that module says, "associates
TBC1D10B with retrograde transport without identifying the Rab". This
change gives the same enzyme its named Rab.

Which activity is altered, and in what direction. Downward, on two
things at once, and through one intermediate: the GTP-loaded vesicle. The
cell already has two fates for it. The RAB3GAP1:RAB3GAP2 GAP in
l11_rab3gap1 hydrolyses the nucleotide and the vesicle becomes docked --
that GAP step is productive. The intrinsic reset in l11_rab3a is not: it
returns the vesicle to the mobile pool and the Rab to GDP, undocked.
TBC1D10B accelerates the second, so raising it converts loaded vesicles
back to mobile ones faster than they can dock. Dense-core docking
therefore falls, and so does the RPH3A capture that reads the same loaded
pool, which leaves more free rabphilin. That is the resolved intermediate
the question asks for: the GAP does not act on docking or on rabphilin
directly, it removes their shared substrate. The loaded pool keeps the
single share declared inside Rab3aResidence in l11_rab3a, which already
allocates it between capture, reset and docking, so this draw joins it and
no second policy is added.

Accounting. One phosphate released per event, the vesicle returned to
`mobile_dense_core_vesicles` and the Rab to `rab3a_gdp`, exactly as the
intrinsic reset in l11_rab3a accounts for it, so the vesicle and Rab
totals are unchanged and only the rate differs. The enzyme is read and
retained: a GAP is a catalyst, and the same TBC1D10B pool continues to
drive the RAB35 switch of l11_tbc1d10b, so one enzyme cohort now serves
two Rabs and its supply sets both. GTP is not spent here; the nucleotide
was already bound when the vesicle was loaded.

Quantities. Measured: none at this scale. Both references are
interaction and activity studies behind the UniProt annotation, with no
rate transferable here, and nothing in the packet gave a TBC1D10B
abundance. Borrowed: the saturable GAP form of l11_rab3gap1 -- unit
turnover with a 1 U half-scale on the loaded cohort -- so the productive
and the aborting GAP act on the same substrate with the same rate law and
the comparison between them is set by enzyme amount rather than by a
built-in preference. Assumed: that TBC1D10B's reset is unproductive,
returning the vesicle to the mobile pool rather than docking it. That is
the key claim. It follows from the annotation being GTPase-activating
with no docking role reported for TBC1D10B and from the vesicle not being
at a docking site when a cytoplasmic GAP finds it, but it is an
assumption, and the alternative -- a GAP whose hydrolysis also docks --
would make TBC1D10B promote secretion rather than oppose it. Limiting
cases: no membrane recruitment, TBC domain specificity or competition
between the two Rabs for the enzyme is resolved, since the enzyme is read
and not bound; and nothing here distinguishes RAB3A from the RAB3B and
RAB3C cohorts that l11_rab3b and l11_rab3c run on the same scheme, which
the annotation does not cover. Implemented without execution on an
illustrative U,T scale; silent without loaded vesicles.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rab3gap1 import inactive, mobile, recruited
from runs.contributions.l11_tbc1d10b import gap as enzyme_pool


class Rab3aAbortiveReset(Component):
    source = (
        "UniProtKB 2026_04 Function section for Q4KMP7 with P20336, "
        "PMID 16923811 and PMID 19077034, for TBC1D10B acting on RAB3A "
        "in the regulation of GTPase activity. Borrow the saturable GAP "
        "form of l11_rab3gap1, unit turnover with a 1 U half-scale on "
        "the loaded cohort, so this GAP and the productive "
        "RAB3GAP1:RAB3GAP2 step act on one substrate with one rate law. "
        "The reset is unproductive: the vesicle returns to the mobile "
        "pool and the Rab to GDP, as the intrinsic reset in l11_rab3a "
        "accounts for it, since nothing reports a docking role for "
        "TBC1D10B. One phosphate per event, water buffered, the enzyme "
        "read and retained so it keeps serving the RAB35 switch too. No "
        "rate, affinity or membrane recruitment is claimed."
    )
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    vesicle: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    hydrolyze = cycle(rate=turnover * enzyme * loaded / (half + loaded),
                      per_cycle=[move(1, loaded, vesicle), form(1, free), form(1, pi)],
                      publish_extent=True)


# No new stock: this acts on pools l11_rab3gap1 declares and returns the vesicle
# and the Rab to the same two it uses, so the totals are untouched.
parts: tuple[Component, ...] = (
    Rab3aAbortiveReset(enzyme=enzyme_pool, loaded=recruited, vesicle=mobile, free=inactive,
                       pi=phosphate_c).named("l11b_tbc1d10b_rab3a_reset"),
)
start: dict[Stock, Quantity] = {}
