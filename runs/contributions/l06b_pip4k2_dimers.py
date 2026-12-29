"""PIP4K2 works as a dimer, and which dimer it is decides the rate.

R-HSA-1675776, "PI5P is phosphorylated to PI(4,5)P2 by PIP4K2 dimers at
the plasma membrane", with PIP4K2A P48426, PIP4K2B P78356 and PIP4K2C
Q8TBX8 as the catalyst group. The packet asks to check the catalytic
subunit and stoichiometry in the event, and the event's own title gives
the answer: the catalyst is a dimer. Every PIP4K2 in this cell is a single
lumped monomer pool, including the surface alpha cohort l06b_pip5k1ab_pi5p
added for the route from plain PI. This module turns that pool into the
subunit it is and assembles the dimers that do the work.

The question in two parts. Enzyme and form: a PIP4K2 homo- or heterodimer,
and the identity of the subunits matters because they are not
interchangeable. The alpha isoform is the active one; beta is orders of
magnitude less active and acts largely as a partner that changes where the
enzyme goes. So an alpha-alpha dimer carries two working sites, an
alpha-beta dimer one, and a beta-beta dimer is treated here as catalytically
silent. Downstream, the product is surface PI(4,5)P2, the pool some twenty
modules read: it recruits AP2 in l11_ap2_seed, is the substrate PLC and the
channel modules draw on, is hydrolysed by SYNJ1's 5-phosphatase domain in
l10_synj1 and by phogrin in l11_ptprn2. What distinguishes this route to it
is that it arrives from PI5P rather than from PI4P, so it does not depend
on PI4KA, and it is the only consumer of surface PI5P in the cell.

Evidence
- Rao, Misra, Boronenkov, Anderson and Hurley, Cell 94, 829 (1998),
  "Structure of type II beta phosphatidylinositol phosphate kinase: a
  protein kinase fold flattened for interfacial phosphorylation". The
  crystal structure is a homodimer with a flat, basic membrane-facing
  surface spanning both subunits. This is the measured basis for the
  event's stoichiometry: the dimer is the membrane-binding unit, not an
  incidental crystal contact.
- Bultsma, Keune and Divecha, Biochem J 430, 223 (2010): PIP4K2B
  interacts with and modulates the nuclear localisation of the
  high-activity PIP4K2A isoform. Measured in human cells: the two isoforms
  heterodimerise, alpha carries the activity, and beta directs where the
  pair is found.
- The alpha-over-beta activity difference is large and repeatedly
  reported, in the thousandfold range in that line of work. This module
  does not carry a sourced figure for it, so rather than code a number it
  cannot cite precisely it treats beta-beta as silent and says so. That is
  an approximation in the conservative direction for the beta homodimer
  and an explicit unknown, not a claim that beta has no activity.
- Packet copy numbers, Niu et al., PMID 35579278, EV2 Tab3: PIP4K2A
  2.44e4 copies per cell, row 4406, and PIP4K2C 3.56e4, row 7540, in
  primary human hepatocytes. Read as context only: they are totals, not
  membrane-recruited active fractions, not resolved into subunit against
  dimer, and there is no mapping from copies to U here. They do say the
  isoforms are present at comparable order, which is why a heterodimer is
  worth carrying at all rather than only the alpha homodimer. No starting
  amount is taken from them.

Measured, borrowed, assumed
- Measured: that PIP4K2 is a dimer, that alpha and beta heterodimerise,
  and that alpha is the active isoform.
- Borrowed: l10_pip4k2a's transfer equation and both of its constants,
  through the SurfaceFourTransfer subclass in l06b_pip5k1ab_pi5p, so the
  surface and endosomal cohorts share one equation and one citation; the
  0.25/(U T) subunit pairing scale of l03_me1_assembly; the 20 T active
  lifetime this kinase family carries in l10_pip4k2a and l11_pip4k2b.
- Derived rather than assumed: the per-dimer turnover. One working site
  per alpha subunit gives 2/T for the alpha homodimer and 1/T for the
  heterodimer against l10_pip4k2a's 1/T per active unit, so the asymmetry
  comes from the stoichiometry and not from a fitted number.
- Assumed: a 0.05/T dissociation, a 20 T dimer residence. The structure
  implies a large and stable interface, and l03_me1_assembly ignores
  dissociation altogether for its oligomer; a slow return is kept here so
  subunits are not permanently trapped and so the beta homodimer is a
  reservoir rather than a sink. No preference between homo- and
  heterodimerisation is assumed; the same pairing constant is used for all
  three, and the mix therefore follows the subunit amounts alone, which is
  what makes the comparison below informative.
- PIP4K2C is left out. It is in the catalyst group and is abundant, but
  this cell gives it an endosomal cohort in l11_pip4k2c with its own
  owner, and there is nothing here to say which dimers it forms at the
  surface. A gamma subunit belongs in this module when there is.

Material and what another component sees
Two subunits go into each dimer and both come back on dissociation; only
the free subunits are retired, so assembled enzyme is protected, the
convention the bound states in these modules follow. The alpha subunit is
one pool feeding two assemblies, so raising beta pulls alpha out of the
alpha homodimer and into the heterodimer, halving the catalytic sites that
alpha brings. That is the mechanism worth running: more total PIP4K2
protein can mean less PI5P turned over. Each transfer spends one ATP for
one ADP and moves one lipid backbone from pm_pi5p to surface_pi45p2,
drawing on both under their owners' ceilings, so the PI4P route through
l11_ap2_pip5k and this one compete for the same ATP and end in the same
pool. Surface PI5P starts at zero and only appears when the type I route of
l06b_pip5k1ab_pi5p runs, so the branch stays silent in the default cell.

Change made in a file this slot already owns: l06b_pip5k1ab_pi5p's surface
type II stock is now the free alpha subunit, named pm_free_pip4k2a, with
its own shared ceiling, and its monomeric transfer component is gone, since
keeping it beside the dimers would be two representations of one enzyme.
That module keeps the SurfaceFourTransfer class, which this one imports, so
the equation still has exactly one definition. Its free alpha still starts
at 1 U with the same supply and loss, but the default is no longer
stationary: alpha now assembles into dimers. Nothing downstream moves
because surface PI5P is zero until the type I route is given a substrate.

Comparison, once execution returns: with a fixed SCP2 pulse and the type I
cohort present, sweep free beta from 0 upward at fixed alpha and follow the
three dimers, surface PI5P and PI(4,5)P2, and the ATP debit. The
expectation to test is non-monotonic: a little beta changes little, more
beta converts alpha homodimers into half-active heterodimers and then into
nothing as beta homodimers take the rest. Count each dimer as two subunits
in the protein balance.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06b_pip5k1ab_pi5p import SurfaceFourTransfer, alpha, five
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SubunitPairing(Component):
    source = (
        "Rao et al., Cell 94, 829 (1998) for the dimer; Bultsma et al., "
        "Biochem J 430, 223 (2010) for the alpha-beta pair. Borrow the "
        "0.25/(U T) subunit pairing scale of l03_me1_assembly and assume a "
        "20 T dimer residence, slow because the interface is large, but not "
        "zero, so subunits are not trapped. One constant for all three "
        "dimers: no preference between homo- and heterodimerisation is "
        "assumed, so the mix follows the subunit amounts."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    pairing = parameter(0.25 / (U * T), nonnegative=True)
    release = parameter(0.05 / T, nonnegative=True)
    join = cycle(
        rate=pairing * first * second,
        per_cycle=[spend(1, first), spend(1, second), form(1, dimer)],
        publish_extent=True,
    )
    part = cycle(
        rate=release * dimer,
        per_cycle=[spend(1, dimer), form(1, first), form(1, second)],
    )


class HomodimerPairing(Component):
    source = (
        "Same scale and residence as SubunitPairing, written separately "
        "because two copies of one pool cannot be given as two fields: the "
        "rate is second order in that pool and two subunits are spent per "
        "dimer, as l03_me1_assembly does for its own oligomer."
    )
    subunit: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    pairing = parameter(0.25 / (U * T), nonnegative=True)
    release = parameter(0.05 / T, nonnegative=True)
    join = cycle(
        rate=pairing * subunit * subunit,
        per_cycle=[spend(2, subunit), form(1, dimer)],
        publish_extent=True,
    )
    part = cycle(
        rate=release * dimer,
        per_cycle=[spend(1, dimer), form(2, subunit)],
    )


# The beta subunit and the three dimers. Alpha is declared and shared by
# l06b_pip5k1ab_pi5p, which this module imports one way only.
beta = cell.stock(cytosol, "pm_free_pip4k2b", U)
homo_a = cell.stock(cytosol, "pm_pip4k2a_homodimer", U)
hetero = cell.stock(cytosol, "pm_pip4k2a_pip4k2b", U)
homo_b = cell.stock(cytosol, "pm_pip4k2b_homodimer", U)
parts: tuple[Component, ...] = (
    HomodimerPairing(subunit=alpha, dimer=homo_a).named("l06b_pip4k2a_homodimer_pairing"),
    HomodimerPairing(subunit=beta, dimer=homo_b).named("l06b_pip4k2b_homodimer_pairing"),
    SubunitPairing(first=alpha, second=beta, dimer=hetero).named("l06b_pip4k2ab_pairing"),
    # Two alpha sites in the homodimer, one in the heterodimer, against
    # l10_pip4k2a's 1/T per active unit. The beta homodimer carries no
    # transfer component: see the note on its activity above.
    SurfaceFourTransfer(enzyme=homo_a, substrate=five, product=pip2, atp=atp_c, adp=adp_c,
                        turnover=2 / T).named("l06b_pip4k2a_homodimer_transfer"),
    SurfaceFourTransfer(enzyme=hetero, substrate=five, product=pip2, atp=atp_c, adp=adp_c,
                        turnover=1 / T).named("l06b_pip4k2ab_transfer"),
    # Free beta feeds two assemblies and its own loss, so it needs a
    # ceiling; the dimers are each spent by one dissociation only.
    Access(pool=beta).named("l06b_pm_free_pip4k2b_access"),
    synthesis(beta, 0.05 * U / T, source=(
        "Assume balanced surface delivery at 1 U, the convention this slot "
        "used for the alpha subunit and l11_scp2 uses for PI4KA. Not taken "
        "from the packet copy numbers, which are totals in another tissue."
    )),
    degradation(beta, 0.05 / T, source=(
        "Borrow the 20 T active lifetime l10_pip4k2a and l11_pip4k2b use "
        "for this kinase family. Loss applies to the free subunit only; "
        "assembled dimers are protected."
    )),
)
start: dict[Stock, Quantity] = {beta: 1 * U, homo_a: 0 * U, hetero: 0 * U, homo_b: 0 * U}
