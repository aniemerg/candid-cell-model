"""MTMR8 only becomes the catalyst of this reaction once MTMR9 is on it.

R-HSA-6809320, "PI(3,5)P2 is dephosphorylated to PI5P by MTMR9-bound
MTMR6 or MTMR8", with MTMR8 Q96EF0 named in the packet as the catalyst
group. The chemistry is in the cell twice over: l03_mtmr6's complex runs
exactly this conversion, and l09_mtmr8 runs it with an MTMR8 cohort. What
neither carries is the qualifier the event puts in its own title. MTMR8's
catalytic cohort arrived through an effective supply at 0.05 U/T, and its
note says so: "model a separate MTMR8 catalytic cohort without allocating
the MTMR6-bound MTMR9". So the named catalyst, MTMR9-bound MTMR8, existed
only as a label. This resolves it, from the same shared adaptor pool
l06b_mtmr9_partner declares for MTMR6, so the two phosphatases now compete
for one MTMR9 and the answer to the earlier MTMR6 claim has a second
claimant.

The question in two parts. Enzyme and form: MTMR8 with MTMR9 bound, not
MTMR8 alone, which is why free MTMR8 is given its own, weaker branch below
rather than left out of the lipid balance. Downstream: the PI5P this makes
goes into the same late endosomal pool that PIP4K2A, PIP4K2B and PIP4K2C
compete for in l10_pip4k2a, l11_pip4k2b and l11_pip4k2c, each of which
installs the 4-phosphate and hands PI(4,5)P2 on; and the same enzyme's
other branch strips the l09_spg11 PI3P patch, which l03_mtmr6's conversion
and SPG11's own occupancy also draw on under a shared ceiling. So forming
the complex changes both what is produced and what the competing readers
of the patch are left.

Evidence
- Zou, Zhang, Marjanovic, Kisseleva, Majerus and Wilson, PNAS 109, 9539
  (2012), the PMID 22647598 l09_mtmr8 already cites: MTMR9 determines the
  enzymatic activity, substrate specificity and autophagy role of MTMR8.
  Measured in human cells and with purified proteins. The activity part
  is what is wired below.
- Zou, Chang, Marjanovic and Majerus, J Biol Chem 284, 2064 (2009), PMID
  19038970: the matching result for MTMR6, and the binding and stability
  measurements that set the subunit lifetimes used here.
- Mochizuki and Majerus, PNAS 100, 9768 (2003): MTMR9 is the partner of
  MTMR7 as well, so three catalytic partners share one adaptor. l10_mtmr7
  records omitting it and can now draw on the same pool.

Measured, borrowed, assumed
- Measured: that MTMR8 binds MTMR9 and that MTMR9 raises MTMR8 activity.
- Borrowed: the association, residence, subunit lifetimes and the solved
  supply convention from l06b_mtmr9_partner's MTMR6 arm, so that the two
  phosphatases differ only where evidence says they differ; l09_mtmr8's
  own LipidHydrolysis equation and both of its scales, reused unchanged
  for the free-MTMR8 branch.
- Assumed: a fifth of the complex's turnover for free MTMR8. The cited
  work reports that MTMR8 needs MTMR9 for activity, not a ratio; a fifth
  encodes "poorly active without it" and is the first value to replace.
  Subunit supply of 0.11 U/T is solved from the balance, as for MTMR6, so
  that the assembled cohort sits at the same 1 U the removed effective
  supply held it at.
- Left as an unknown rather than a zero: the same work reports that MTMR9
  changes MTMR8's substrate specificity, not only its rate. The free
  branch here keeps the complex's own split between stripping PI3P and
  converting PI(3,5)P2, because the direction of that shift is not
  resolved into these two cycles from what is cited. A specificity
  difference belongs in the two cycle rates once it is, and would change
  how much of the patch survives, not only how fast.
- Compartment: the event names the plasma membrane. This cell has no
  plasma membrane PI(3,5)P2 pool and nothing that makes one, so the named
  catalyst is resolved where its substrate actually is, on the late
  endosomal pool of l03_mtmr6, and the membrane label is the
  approximation. Putting it at the surface would have meant inventing both
  a PI(3,5)P2 pool and a producer for it.

Material and what another component sees
Both subunits are conserved: assembly spends one of each and dissociation
returns them; only the free forms are retired, and the assembled cohort is
retired by its own owner in l09_mtmr8. Because MTMR9 is one pool, raising
MTMR8 now lowers assembled MTMR6:MTMR9 and the late endosomal PI5P that
depends on it, and the reverse. Free MTMR8 rises when the adaptor is
short and is then lost four times faster than it would be in the complex,
the same stabilisation asymmetry the MTMR6 arm carries.

Changes made in other owners' files, with the reason. l09_mtmr8 no longer
adds an effective synthesis for its cohort, because that rate absorbed the
assembly now modelled here and keeping both would give it two births;
retirement stays there and that file gains the one shared-access policy
the cohort now needs, since dissociation and retirement both draw on it.
In l06b_mtmr9_partner, which this module and its MTMR6 arm both own, the
MTMR9 supply rises from 0.10 to 0.15 U/T: one adaptor now feeds two
assemblies, and the rate is solved from the combined balance so both
complexes still sit at 1 U. No import was added to l09_mtmr8, so nothing
points back here.

Comparison, once execution returns: at fixed MTMR9 supply, raise free
MTMR8 and follow both complexes, the free subunits, the PI3P patch, late
endosomal PI(3,5)P2 and PI5P, and the PI(4,5)P2 the three PIP4Ks make
from it. Then hold MTMR8 and starve MTMR9 to separate competition for the
adaptor from loss of either phosphatase.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06b_mtmr9_partner import PartnerBinding, mtmr9
from runs.contributions.l09_mtmr8 import LipidHydrolysis, bis, enzyme as assembled, five, plain
from runs.contributions.l09_spg11 import patch
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PoorlyActiveMtmr8(LipidHydrolysis):
    source = (
        "PMID 22647598: MTMR8 needs MTMR9 for activity. Reuse l09_mtmr8's "
        "equation and both scales unchanged and assume a fifth of the "
        "complex's turnover, so the unpartnered phosphatase is present in "
        "the lipid balance rather than silently absent. The reported shift "
        "in substrate specificity is not represented: the split between "
        "stripping PI3P and converting PI(3,5)P2 is left as the complex's."
    )


mtmr8 = cell.stock(cytosol, "free_mtmr8", U)
binding = PartnerBinding(
    phosphatase=mtmr8, adaptor=mtmr9, held=assembled,
).named("l06b_mtmr8_mtmr9_binding")
parts: tuple[Component, ...] = (
    binding,
    PoorlyActiveMtmr8(enzyme=mtmr8, mono=patch, bis=bis, plain=plain, five=five,
                      pi=phosphate_c, turnover=0.2 / T).named("l06b_free_mtmr8_hydrolysis"),
    Access(pool=mtmr8).named("l06b_free_mtmr8_access"),
    synthesis(mtmr8, 0.11 * U / T, source=(
        "Solved from the balance, not measured: with the loss below and "
        "the assembly above this holds the cohort at the 1 U its removed "
        "effective supply held it at in l09_mtmr8."
    )),
    degradation(mtmr8, 0.2 / T, source=(
        "Borrow the 5 T unpartnered lifetime assumed for free MTMR6 in "
        "l06b_mtmr9_partner, against the 20 T l09_mtmr8 keeps for the "
        "assembled cohort. Loss applies to the free form only."
    )),
)
start: dict[Stock, Quantity] = {mtmr8: 0.3 * U}
