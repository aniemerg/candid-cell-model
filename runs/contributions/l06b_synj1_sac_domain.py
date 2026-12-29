"""SYNJ1's second domain, which returns surface PI4P to plain PI.

R-HSA-1676203, "PI(3,5)P2 is dephosphorylated to PI5P by SYNJ/MTMs at the
plasma membrane", names MTM1, MTMR1, MTMR14, SYNJ1 and SYNJ2 as its
catalyst group. The reaction itself is already in the cell: l10_mtm1 runs
late endosomal PI(3,5)P2 to PI5P with MTM1, and l06b_mtmr8_mtmr9 and
l03_mtmr6 run it with the MTMR9-bound phosphatases. What is missing from
the group is the domain that makes SYNJ a member of it at all. l10_synj1
models only the 5-phosphatase half of the protein and says so: "Omit Sac1
activity during the initial pulse." That half takes surface PI(4,5)P2 to
PI4P and stops. In the cell the same polypeptide then takes PI4P to PI,
and that is what is added here.

The question in two parts. Enzyme and form: the polyphosphoinositide
phosphatase (Sac1) domain of SYNJ1, a second catalytic site on the
molecule l10_synj1 already supplies, acting on a monophosphate rather than
the bisphosphate its other domain takes. Downstream, the product is what
distinguishes it: PI4P can only go forward to PI(4,5)P2, while plain PI
re-enters the cycle at its start. It is the substrate PI4KA re-uses in
l11_scp2 and the substrate the type I PIPK route of l06b_pip5k1ab_pi5p
takes to PI5P, so clearing a lipid to PI, rather than to PI4P, returns it
to a branch point instead of a dead end. With this step the surface
inositide cycle closes: PI to PI4P to PI(4,5)P2 by l11_ap2_pip5k, back to
PI4P by the 5-phosphatase domain, and back to PI here.

Evidence
- Guo, Stolz, Lemrow and York, J Biol Chem 274, 12990 (1999), the event's
  first reference, PMID 10224048: the Sac1-like domains of yeast SAC1,
  INP52 and INP53 and of human synaptojanin encode polyphosphoinositide
  phosphatases, hydrolysing PI3P, PI4P and PI(3,5)P2. Measured with
  recombinant domains on defined substrates. This is the measured basis
  both for SYNJ's membership in the Reactome catalyst group and for the
  reaction coded below.
- l10_synj1 carries the 5-phosphatase domain, its O43426 RHEA:19797
  annotation and its kinetic scales, and supplies the enzyme cohort. That
  cohort is read here and not consumed, and no second supply or loss is
  added: one owner each, and it stays l10_synj1.
- Packet copy numbers, Niu et al., PMID 35579278, EV2 Tab3: SYNJ2 3.42e3
  copies per cell in primary human hepatocytes, row 2177. Read as context
  only and not used: it is the other paralog, a tissue with no synaptic
  cohort, a total rather than a membrane-recruited active fraction, and
  there is no mapping from copies to U here. No starting amount is
  changed, and the enzyme cohort stays at the 0 U conditional pulse its
  owner set.

Measured, borrowed, assumed
- Measured: that the Sac1 domain of human synaptojanin hydrolyses PI4P,
  and that it is a distinct catalytic site from the 5-phosphatase.
- Borrowed: the 1 U half occupancy in surface lipid and the per-unit
  turnover scale of l10_synj1's own 5-phosphatase domain.
- Assumed: one half of that turnover for the Sac1 domain. No relative
  rate between the two domains is reported in the cited work. A half is a
  placeholder that keeps the two-step clearance ordered, so PI4P builds up
  transiently on the way to PI instead of passing straight through, and it
  is the first value to replace. The two domains are treated as
  independent sites on one molecule, so neither saturates the other; a
  processive hand-off from one domain to the next, which the geometry of
  the protein makes plausible, is not modelled and would couple them.
- Not attempted: the same domain's measured activity on PI(3,5)P2, the
  reaction the event is named for. There is no plasma membrane PI(3,5)P2
  pool in this cell and nothing that makes one, and the late endosomal
  pool already has three phosphatases on it, so a fourth placed where
  SYNJ1 does not act would add nothing. Its PI3P activity is likewise
  left out: the PI3P in this cell belongs to autophagic and endosomal
  patches with their own owners, l09_pi3p and l09_spg11.

Material and what another component sees
One lipid backbone moves from pm_pi4p to pm_pi per event and one free
phosphate goes to the shared cytosolic pool; nothing is created and the
enzyme is retained. Both pools carry a policy from their owners, pm_pi4p
in l05_orp6 and pm_pi in l11_scp2, so this draw is shared with the
competing readers: ORP6's PS exchange, PIK3C2A, the AP2-docked PIP5K1C
and INPP5K on the PI4P side, and PI4KA and the type I PIPK route on the PI
side. Giving SYNJ1 a cohort therefore lowers surface PI4P and
PI(4,5)P2 together, since the 5-phosphatase domain feeds the pool this
one drains, and raises surface PI, which both re-phosphorylation routes
then compete for. The branch is silent in the default cell, because the
enzyme cohort starts at zero.

Comparison, once execution returns: with a fixed SCP2 pulse supplying
surface PI, raise the SYNJ1 cohort and follow PI, PI4P, PI(4,5)P2, PI5P
and free phosphate, with the Sac1 branch present and absent. The
difference between the two is the backbone that returns to the branch
point rather than stalling as PI4P.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_orp6 import pm_pi4p
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_synj1 import active
from runs.contributions.l11_scp2 import surface as pm_pi


class SacDomainHydrolysis(Component):
    source = (
        "PMID 10224048, recombinant Sac1 domain on defined substrates. "
        "Direction and substrate measured; no rate. Borrow l10_synj1's 1 U "
        "half occupancy in surface lipid and assume one half of its "
        "5-phosphatase turnover, a placeholder that orders the two steps "
        "rather than a measurement. A second, independent catalytic site "
        "on the same molecule: the enzyme stock is read, never consumed, "
        "and the two domains do not saturate each other. One phosphate "
        "released to the cytosol per lipid, the backbone retained, water "
        "and Mg buffered and acyl species lumped, as in l10_synj1."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * enzyme * substrate / (half + substrate),
        per_cycle=[move(1, substrate, product), form(1, pi)],
        publish_extent=True,
    )


# No new stock and no new enzyme cohort: the substrate, the product and
# the enzyme all belong to other owners, and the phosphate goes to the
# shared cytosolic pool.
parts: tuple[Component, ...] = (
    SacDomainHydrolysis(enzyme=active, substrate=pm_pi4p, product=pm_pi,
                        pi=phosphate_c).named("l06b_synj1_sac_pi4p_to_pi"),
)
start: dict[Stock, Quantity] = {}
