"""MTMR9 is the shared partner MTMR6 has to hold to be stable and active.

R-HSA-6809309, "MTMR6 binds MTMR9". l03_mtmr6 already carries what the
assembled complex does to lipid: it strips PI(3,5)P2 to PI5P on the late
endosomal PI3P patch of l09_spg11 and competes with that patch's own
occupancy. What it did not carry is the binding itself. Its
endosomal_mtmr6_mtmr9 stock arrived through an effective supply at
0.05 U/T, a fixed rate that absorbed exactly this assembly. This module
resolves it into the two subunits, so the question the claim asks has an
answer in the code: the free partner that becomes limiting is MTMR9, the
catalytically dead adaptor, and free MTMR6 is what pays for being without
it, because it is the unpartnered form that turns over fast.

Three modules record MTMR9 as the piece they left out. l03_mtmr6 names the
complex but supplies it whole; l10_mtmr7, "Omit MTMR9 stimulation observed
on the soluble substrate"; l09_mtmr8, "model a separate MTMR8 catalytic
cohort without allocating the MTMR6-bound MTMR9". The adaptor pool and its
one allocation policy are declared here so the other two can draw on it
from their own files without a second declaration.

Evidence
- Zou, Chang, Marjanovic and Majerus, J Biol Chem 284, 2064 (2009),
  "MTMR9 increases MTMR6 enzyme activity, stability, and role in
  apoptosis". This is the reference the packet cites for the event, PMID
  19038970. Measured in human cells and with purified proteins: MTMR9
  binds MTMR6 through its coiled-coil region, raises MTMR6 phosphatase
  activity, and raises MTMR6 protein level and stability. Three facts,
  two of which land directly below.
- Mochizuki and Majerus, PNAS 100, 9768 (2003): MTMR9 is also the partner
  of MTMR7 and raises its activity. Zou et al., PNAS 109, 9539 (2012),
  the PMID 22647598 that l09_mtmr8 cites: MTMR9 determines MTMR8 activity
  and substrate specificity. One adaptor, at least three catalytic
  partners, which is why it is the limiting one.

Measured, borrowed, assumed
- Measured: that the complex forms, that MTMR9 stabilises MTMR6, and that
  MTMR9 raises MTMR6 activity.
- Borrowed: 1/(U T) association, the scale this cell uses for a committed
  two-protein contact; the 20 T assembled lifetime l03_mtmr6 set for the
  complex, left with its owner.
- Assumed: a 10 T residence for the complex, longer than the generic 2 T
  because the coiled-coil contact is constitutive rather than a sampling
  event; a fourfold faster loss of free MTMR6 than of the complex, so a
  5 T unpartnered lifetime against the 20 T assembled one. The direction
  is measured, the factor is not: the cited chase shows stabilisation, not
  a rate. That factor is the first value to replace. Subunit supplies of
  0.11 and 0.10 U/T are not independent evidence either; they are solved
  from the balance so that the assembled complex sits at the same 1 U the
  removed effective supply held it at, which is what replacing a lumped
  rate should leave unchanged.

Activity, stated rather than modelled
The measured activation of MTMR6 by MTMR9 is represented only by which
form carries catalysis: l03_mtmr6's conversion reads the complex, and free
MTMR6 drives nothing. Free MTMR6 is not inactive in the cell, and this is
an unknown here rather than a zero. It is left out for a structural
reason worth recording: the access policy for the shared PI3P patch lives
inside l03_mtmr6's single conversion component, so a second, weaker
instance for free MTMR6 would declare a second policy on the same patch.
A free-enzyme branch belongs in that component, as an extra pair of
cycles reading a separate enzyme stock, whenever its owner wants it.

Material and what another component sees
Both subunits are conserved: assembly spends one of each and dissociation
returns them, and only the free forms are retired. Removing MTMR9, or
slowing its supply, now lowers assembled MTMR6:MTMR9, and everything
downstream of l03_mtmr6 follows with it: less PI(3,5)P2 consumed, less
late endosomal PI5P and less phosphate formed, and more of the l09_spg11
PI3P patch left to that complex's own occupancy, since the conversion
competes with it for the same patch under a shared ceiling. Free MTMR6
rises at the same time and is then lost four times faster than it would
be in the complex, so the subunit total falls too, which is the
stabilisation the cited chase measured. The PIKfyve arm of l03_mtmr6,
which supplies PI(3,5)P2 and keeps its own effective supply, is untouched.

Change made in another owner's file, with the reason: l03_mtmr6 no longer
adds an effective synthesis for endosomal_mtmr6_mtmr9, because that rate
absorbed the assembly now modelled here and keeping both would give the
complex two births. Retirement of the complex stays there, its one owner,
and that file gains the one shared-access policy the complex now needs,
since dissociation and retirement both draw on it. PIKfyve keeps its own
supply and loss. No import was added there, so nothing points back here.

Comparison, once execution returns: at fixed PIKfyve, sweep MTMR9 supply
from zero upward and follow free MTMR6, free MTMR9, the complex, late
endosomal PI5P and the free PI3P patch. Count the complex once toward
each subunit and compare subunit totals with and without the fourfold
free-MTMR6 hazard to separate stabilisation from assembly.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_mtmr6 import active as assembled
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PartnerBinding(Component):
    source = (
        "PMID 19038970. Coiled-coil contact measured; no rate reported. "
        "Borrow 1/(U T) association for a committed two-protein contact "
        "and assume 10 T residence, five times the generic sampling "
        "residence, because the contact is constitutive. One MTMR6 and "
        "one MTMR9 per complex, both returned on dissociation."
    )
    phosphatase: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    pair = cycle(
        rate=association * phosphatase * adaptor,
        per_cycle=[spend(1, phosphatase), spend(1, adaptor), form(1, held)],
        publish_extent=True,
    )
    separate = cycle(
        rate=release * held,
        per_cycle=[spend(1, held), form(1, phosphatase), form(1, adaptor)],
    )


# The shared adaptor and the unpartnered phosphatase. One declaration, one
# starting amount and one policy each, all here; l10_mtmr7 and l09_mtmr8
# can import the adaptor and spend it without adding a policy of their own.
mtmr6 = cell.stock(cytosol, "free_mtmr6", U)
mtmr9 = cell.stock(cytosol, "free_mtmr9", U)
binding = PartnerBinding(
    phosphatase=mtmr6, adaptor=mtmr9, held=assembled,
).named("l06b_mtmr6_mtmr9_binding")
parts: tuple[Component, ...] = (
    binding,
    Access(pool=mtmr6).named("l06b_free_mtmr6_access"),
    Access(pool=mtmr9).named("l06b_free_mtmr9_access"),
    synthesis(mtmr6, 0.11 * U / T, source=(
        "Solved from the balance, not measured: with the loss below and "
        "the assembly above this holds the complex at the 1 U its removed "
        "effective supply held it at in l03_mtmr6."
    )),
    synthesis(mtmr9, 0.20 * U / T, source=(
        "Solved from the same balance, now for three assemblies: the MTMR8 "
        "arm in l06b_mtmr8_mtmr9 and the soluble MTMR7 arm in "
        "l10_mtmr7_soluble both draw on this same adaptor. The rate went "
        "from 0.10 to 0.15 U/T when MTMR8 arrived and from 0.15 to "
        "0.20 U/T when MTMR7 did, so all three complexes still sit near "
        "1 U. MTMR9 is a pseudophosphatase, so this supply stands for "
        "translation and arrival only, with no catalytic maturation to "
        "absorb. A fourth partner would raise it again; the point of one "
        "owner is that the rate is solved in one place."
    )),
    degradation(mtmr6, 0.2 / T, source=(
        "PMID 19038970 measured stabilisation of MTMR6 by MTMR9 but no "
        "rate. Assume a 5 T unpartnered lifetime, fourfold shorter than "
        "the 20 T l03_mtmr6 keeps for the complex. Loss applies to the "
        "free form only; the assembled complex is retired by its owner."
    )),
    degradation(mtmr9, 0.1 / T, source=(
        "Assume a 10 T free lifetime for the adaptor, between the free "
        "and assembled phosphatase, with no measurement to place it."
    )),
)
start: dict[Stock, Quantity] = {mtmr6: 0.3 * U, mtmr9: 0.5 * U}
