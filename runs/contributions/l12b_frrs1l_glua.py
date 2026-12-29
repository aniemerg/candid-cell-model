"""The FRRS1L inner core licenses assembled ER AMPA receptors for export
and is released with them, so a finite core limits surface delivery.

Implemented and parse-checked only. Not exercised in a run: no step,
import or simulation of this module has been performed, so nothing here
is demonstrated behaviour.

Evidence
--------
Q9P0K9 (UniProtKB 2026_04, FRRS1L): cell membrane and synapse,
"important modulator of glutamate signaling pathway", GO:1900449
involved_in regulation of glutamate receptor signaling pathway (IMP,
PMID 27236917) and GO:0045505 enables dynein intermediate chain binding
(IEA).

The dynein term is not modelled. It is an electronic annotation with no
experiment, partner, compartment or direction behind it, and this cell
now has two experimentally grounded intermediate-chain cohorts
(l01_dync1i1, l12b_dync1i2) that a speculative edge would disturb; the
record does not say which chain, which site or in which direction. The
glutamate-receptor term, the one with an experiment, is what is built.

PMID 27236917 (Madeo et al. 2016, Am J Hum Genet 98:1249-1255) is the
IMP record: human loss-of-function variants in FRRS1L. Only its
implication for normal physiology is used here - FRRS1L is required for
normal glutamate receptor function - and no disease state is modelled.

PMID 28675162 (Brechet et al. 2017, Nat Commun 8:15910) and
PMID 31604597 (Schwenk et al. 2019, Neuron 104:680-692) give the step,
both from native brain AMPA-receptor complex proteomics with knockouts
in mouse neurons. Measured there: FRRS1L, with CPT1C, forms the inner
core of endoplasmic-reticulum AMPA-receptor biogenesis complexes; it
binds early, acts on assembling receptors inside the ER, and is released
before the receptor leaves the ER, so it is not part of the mature
surface complex. Loss of FRRS1L reduces, but does not abolish, surface
AMPA receptors and synaptic transmission.

What is coded
-------------
The partner recruited and released is the assembled ER GluA1/GluA2
receptor of l06_cpeb3 and l12_rab39b. A finite FRRS1L core takes one
assembled receptor from the ER pool, and the release step hands the
receptor on as export-ready while returning the core, which is the
measured point: the core is retained, not consumed, and leaves before
the receptor does. CPT1C, the other inner-core subunit, is already in
this cell as the ER enzyme of l11_cpt1c, which supplies GluA1 chains
into the same assembly line; the two are kept as separate owners and no
joint core particle is declared.

The second step whose amount changes is the export route of
l12_rab39b: licensed receptors enter its export-ready pool, so the
COPII budding of l11_copii, the Golgi stage and surface GluA2-containing
receptors all rise with FRRS1L, while the ER pool shared with the
RAB39B:PICK1 selection falls.

Approximations, stated
----------------------
Simplification, flagged: this licensing runs parallel to the
RAB39B:PICK1 selection of l12_rab39b rather than before it. In the
records the inner core is released inside the ER and the PICK1 handoff
is later, so the two should be sequential, with one licensed
intermediate between them. Making them sequential means the owner of
that route declaring the intermediate and rewiring its selection onto
it; a stock declared here and imported back there would be the
reciprocal import this cell forbids. Until then the RAB39B route is left
exactly as it was, which also keeps FRRS1L-free delivery possible, as
the knockouts above require.

Assumed: one core per assembled tetramer, and that every engagement
completes rather than releasing the receptor unlicensed, so there is no
futile cycle. Assumed: the 1/(U T) encounter scale, as used by the
receptor assembly of l06_cpeb3 and the PICK1 handoff, and a 1/T
licensing hazard, matching that handoff rate, so the core turns over on
the same timescale as the step it feeds. Neither paper reports a rate
for the ER residence of the core, and the licensing hazard absorbs the
whole assembly-line interval: subunit pairing checks, the other inner
and outer core subunits and the release itself.

Unknown, not zero: no FRRS1L by default. The cohort is a supplied input,
as the ER chains and the Rab are; this cell has no FRRS1L translation
and none is declared here.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l12_rab39b import er, ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InnerCoreLicensing(Component):
    source = (
        "PMID 28675162 and PMID 31604597: FRRS1L is the inner core of ER "
        "AMPA-receptor biogenesis complexes, acts on assembling receptors "
        "in the ER and is released before the receptor leaves it, so the "
        "core is returned here and the receptor goes on as export-ready. "
        "Measured in direction and in order only; the rates are the "
        "1/(U T) encounter and 1/T handoff borrowed from l06_cpeb3 and "
        "l12_rab39b. One core per tetramer is assumed, and the licensing "
        "hazard absorbs the rest of the assembly line."
    )
    core: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    licensing = parameter(1 / T, nonnegative=True)
    engage = cycle(
        rate=association * core * receptor,
        per_cycle=[spend(1, core), spend(1, receptor), form(1, bound)],
    )
    complete = cycle(
        rate=licensing * bound,
        per_cycle=[spend(1, bound), form(1, core), form(1, licensed)],
        publish_extent=True,
    )


core = cell.stock(cytosol, "er_frrs1l_core", U)
bound = cell.stock(cytosol, "er_frrs1l_glua_receptor", U)
# The ER receptor pool now has two drawers, this one and the RAB39B:PICK1
# selection, so its policy is added in its owner file l12_rab39b. The
# export-ready pool is only formed into here. The core and the bound
# state each have one drawer, so neither needs a policy.
parts: tuple[Component, ...] = (
    InnerCoreLicensing(core=core, receptor=er, bound=bound,
                       licensed=ready).named("l12b_frrs1l_glua_licensing"),
)
# At equal GluA1 and GluA2 chain supply, vary the core and compare the
# ER pool left for the RAB39B:PICK1 selection, COPII occupancy and
# surface GluA2-containing receptors. Free plus bound core is fixed, and
# every receptor leaving the ER pool here reappears as export-ready.
start: dict[Stock, Quantity] = {core: 0 * U, bound: 0 * U}
