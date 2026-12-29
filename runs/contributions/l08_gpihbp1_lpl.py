"""GPIHBP1:HSPG holds the LPL dimer, and a proprotein convertase cuts
it loose (R-HSA-6784628, Reactome human release 99, "PCSK6,FURIN
mediate dissociation of 2 x LPL from GPIHBP1:HSPG:LPL dimer").

The pool that is depleted, and where the material goes. The depleted
pool is the platform-held lipase: GPIHBP1 with heparan sulphate
proteoglycan, carrying one LPL dimer, which this module declares
because the cell had no GPIHBP1 at all. l02_lpl says so in its own
first lines -- it selects "an extracellular unprotected cohort with
permissive APOC2, excluding GPIHBP1-bound material". So the lipase
existed in exactly one state, accessible and unprotected, and the
state the event's reaction consumes was missing. What is released goes
to that accessible pool, where it does two things it could not do
while held: it hydrolyses triolein to monoolein and two fatty acids
(l02_lpl, feeding the oleate pool that FATP4 traps in l08_fatp4), and
it becomes vulnerable to the ANGPTL4 N-terminal fragment that l02_lpl
already uses as an inactivating hazard -- the fragment PCSK6 itself
makes at the surface in l05_cangptl4. One convertase pool therefore
sits on both sides of the same lipase: it liberates the enzyme and it
makes the agent that destroys it.

Measured. PMID 16109723 (Jin et al. 2005) gives the enzymology: the
proprotein convertase cleavage of endothelial lipase occurs
immediately after RNKR, a known PC recognition sequence; some PCs but
not all cleave there; knockdown of individual PCs shows PCs are the
proteases that do it in human endothelial cells; and a homologous site
in LPL is also cleaved by PCs. PMID 17088546 (Sukonina et al. 2006)
gives the ANGPTL4 mechanism the released lipase meets: the N-terminal
coiled-coil domain binds LPL transiently and converts catalytically
active dimers into inactive but still folded monomers with decreased
heparin affinity, at less than equimolar ratios, strongly temperature
dependent, and without consuming the ANGPTL4 -- which is why l02_lpl
treats the fragment as a catalytic hazard rather than a stoichiometric
one, and why it is read and not spent here either. PMID 26934567
(Stitziel et al. 2016, NEJM) is the human outcome: carriers of ANGPTL4
loss-of-function alleles have triglyceride levels 35% lower than
non-carriers, confirming in people that this inhibition is what sets
circulating triglyceride.

A disagreement left visible, not hidden. Reactome curates the reaction
as dissociation, with LPL as the output, and that is what is
implemented: the two chains go to the accessible active pool. Jin et
al. show that the PC cut at the homologous LPL site inactivates the
lipase, which would route them to the unfolded pool l02_lpl declares
instead. Which of the two the human surface does is not settled by
either source, the event's curation is the item being implemented, and
switching the destination is a one-line change in the cycle below. It
is recorded here rather than resolved.

What changes over time. Accessible LPL is captured two chains at a
time onto a free platform, which protects it; the convertase then
consumes platforms and returns the chains. Opposing changes on both
sides of each step: free platform and accessible lipase fall together
as the complex forms, and the complex and the intact GPIHBP1 fall
together as it is cut, while accessible lipase and the shed
ectodomain rise. Stoichiometry follows the event: two LPL per
platform, released together.

Measured, borrowed and assumed. Measured: the convertase recognition
site and that PCs cleave the homologous LPL site; the ANGPTL4
mechanism and its human triglyceride effect; the two-LPL
stoichiometry, from the event. Nothing here is a measured rate. The
capture and cleavage coefficients are the cell's dilute 1/(U T) and
1/(U**2 T) encounter scales, the same ones l05_cangptl4 borrows for
PCSK6 cutting its own substrate, so the two convertase jobs run on one
scale -- an assumption, since a complex on a proteoglycan is not a
soluble chain. What the capture coefficient absorbs: the heparan
sulphate chain itself, which is implicit in the platform rather than a
pool, and the LPL dimerisation step, since l02_lpl counts chain
equivalents and the event counts a dimer -- two chains captured per
platform is how those two conventions are reconciled.

The supplied GPIHBP1 cohort is the conditional. GPIHBP1 is a capillary
endothelial protein and this reference cell is hepatic throughout, so
its effective surface delivery defaults to zero and the route is
silent until it is supplied, exactly as l02_lpl's own lipase and
l06_apobr's receptor are. With none supplied the existing unprotected
comparison is untouched. The shed ectodomain is cleared first order
and leaves this balance; no plasma GPIHBP1 pool is asserted.
Hepatocyte half-lives for the regulators are of record and set nothing
here: PCSK6 21.743 and 20.052 h, ANGPTL3 24.826 and 24.568 h,
ANGPTL4 33.229 and 36.5 h in non-dividing primary human hepatocytes
(PMID 29449567, Data 2, rows 7250, 6724, 6725), gene level, in a
tissue that is not the capillary endothelium, and the convertase and
the fragment keep the turnover their own owners give them. ANGPTL3 and
ANGPTL8, which the event lists as regulators alongside ANGPTL4, have
no pool in this cell and none is invented: unknown, not zero.

Ownership: l02_lpl keeps the accessible and unfolded lipase pools and
their clearance, l02_pcsk6 keeps the convertase, l05_cangptl4 keeps the
ANGPTL4 fragment, and this module owns the platform, the complex, the
shed ectodomain and the two reactions.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l02_lpl import active as lipase
from runs.contributions.l02_pcsk6 import enzyme as convertase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PlatformCapture(Component):
    """Two accessible LPL chains onto one GPIHBP1:HSPG platform.

    The heparan sulphate chain is implicit in the platform. Capture is
    second order in the lipase because the event's cargo is a dimer and
    l02_lpl counts chain equivalents.
    """

    source = (
        "R-HSA-6784628 gives the complex and its two-LPL stoichiometry. "
        "No binding constant is carried here, so borrow the cell's "
        "dilute 1/(U T) encounter scale. Protection of the held lipase "
        "from the ANGPTL4 fragment is a consequence of its being a "
        "separate pool from the accessible one l02_lpl exposes to that "
        "hazard, not an asserted rate."
    )
    platform: Stock = reads_amount(U)
    lipase: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * platform * lipase * lipase / (1 * U),
                 per_cycle=[spend(1, platform), spend(2, lipase), form(1, complexed)],
                 publish_extent=True)


class ConvertaseRelease(Component):
    """The convertase cuts the platform and the two chains come off.

    The enzyme is read and retained. The ectodomain leaves as a shed
    fragment; the lipase returns to the accessible pool, per the
    event's curation.
    """

    source = (
        "PMID 16109723: PCs cleave endothelial lipase immediately after "
        "RNKR, only some PCs do it, knockdown shows PCs are the "
        "responsible proteases in human endothelial cells, and a "
        "homologous site in LPL is cleaved by PCs too. No rate is "
        "reported, so borrow the dilute 1/(U**2 T) scale l05_cangptl4 "
        "uses for this same convertase on its own substrate. Water "
        "buffered, enzyme retained."
    )
    enzyme: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    lipase: Stock = reads_amount(U)
    shed: Stock = reads_amount(U)
    cutting = parameter(1 / (U * U * T), nonnegative=True)
    release = cycle(rate=cutting * enzyme * complexed,
                    per_cycle=[spend(1, complexed), form(2, lipase), form(1, shed)],
                    publish_extent=True)


platform = cell.stock(cytosol, "surface_gpihbp1_hspg", U)
complexed = cell.stock(cytosol, "gpihbp1_hspg_lpl_dimer", U)
shed = cell.stock(cytosol, "shed_gpihbp1_ectodomain", U)
parts: tuple[Component, ...] = (
    PlatformCapture(platform=platform, lipase=lipase,
                    complexed=complexed).named("l08_gpihbp1_lpl_capture"),
    ConvertaseRelease(enzyme=convertase, complexed=complexed, lipase=lipase,
                      shed=shed).named("l08_gpihbp1_convertase_release"),
    Access(pool=platform).named("l08_surface_gpihbp1_hspg_access"),
    Access(pool=complexed).named("l08_gpihbp1_hspg_lpl_dimer_access"),
    Access(pool=shed).named("l08_shed_gpihbp1_access"),
    synthesis(platform, 0 * U / T,
              source="Optional capillary endothelial GPIHBP1 cohort; none in this "
                     "hepatic reference cell. Lumps transcription, GPI anchoring, "
                     "surface delivery and the proteoglycan it sits on."),
    degradation(platform, 0.05 / T,
                source="Assume a 20 T surface lifetime, as l02_lpl assumes for free "
                       "lipase clearance. Not measured; the held complex is not "
                       "retired separately."),
    degradation(shed, 0.1 / T,
                source="Assume a 10 T residence for the released ectodomain. It "
                       "leaves this balance; no plasma pool is asserted."),
)
# Illustrative: supply the platform against the existing accessible
# lipase and triolein pulse and compare monoolein production and the
# ANGPTL4-driven unfolded pool with the platform present and absent, then
# vary PCSK6 to move the lipase between held and accessible states.
# Count each lipase chain once across accessible, held (two per
# complex) and unfolded, and each platform once across free, held and
# shed.
start: dict[Stock, Quantity] = {platform: 0 * U, complexed: 0 * U, shed: 0 * U}
