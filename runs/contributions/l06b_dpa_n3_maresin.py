"""The same ALOX12 site, run on the n-3 pentaene instead of DHA.

R-HSA-9026007, "ALOX12:Fe2+ dehydrogenates 14(S)-Hp-DPAn-3 to
13,14-epoxy-DPAn-3", in Biosynthesis of DPAn-3-derived maresins, with its
named predecessor R-HSA-9026006, the oxygenation that makes the peroxide.
l10_alox12_maresin built this whole architecture for DHA: one ALOX12 pool
makes 14(S)-HpDHA from free acid and O2, dehydrates it to the
13S,14S-epoxide, GPX1 diverts the peroxide to the alcohol, the peroxide
itself slows epoxidation allosterically, and EPHX2 opens the epoxide to
maresin 2. The n-3 docosapentaenoate series runs the same chemistry at the
same site, one double bond short, and none of it is here.

The question as asked. What limits the step: the peroxide, and above it
the free acid, the shared iron-loaded ALOX12 cohort and molecular O2. The
peroxide limit is doubly real, because GPX1 competes for it and because it
inhibits its own dehydration allosterically, both measured for the DHA
analogue and borrowed here. How it affects the next use of the product:
the 13,14-epoxide is the branch point of the series, hydrolysed by EPHX2
to the n-3 diol and opened non-enzymatically to isomers, so what reaches
the resolvin-like diol depends on how much epoxide survives the hydrolase
and the opening.

What another component sees: free acid, the ALOX12 cohort, O2, GPX1, GSH
and EPHX2 are all shared with the arachidonate branch in l11_alox12 and the
DHA branch in l10_alox12_maresin. This branch spends O2 and GSH from the
same pools, so running an n-3 pulse lowers the glutathione available to
reduce 14(S)-HpDHA and the oxygen available for 12S-HPETE. The enzymes are
read and retained, as in both neighbours, so none is withdrawn.

Evidence
- Dalli, Colas and Serhan, Sci Rep 3, 1940 (2013), the event's reference
  PMID 23736886: the n-3 docosapentaenoate series of immunoresolvents,
  including the 14-lipoxygenation of DPAn-3 and the 13,14-epoxide that
  gives the DPAn-3 maresins. This establishes that the series exists and
  that ALOX12 runs it; it does not supply kinetics.
- Everything quantitative here is l10_alox12_maresin's, measured for DHA:
  Freedman et al. 2020 Biochemistry 59:1832 (PMID 32324389) for the
  h12-LOX efficiency, the 81/19 product split, the 0.0024/14.0 epoxidation
  ratio and the 3.5 µM allosteric Kd; Deng et al. 2014 (PMID 25036362) for
  equal arachidonate and DHA efficiency; Dalli et al. 2013 (PMID 23504711)
  for conversion of the epoxide by a hydrolase other than LTA4H. That
  module's component is reused unchanged, so those citations and scales
  have one definition in the cell and this file adds no second version of
  the equation.

Measured, borrowed, assumed
- Measured: that the n-3 series exists and is made at the 12-LOX site.
- Borrowed, and this is the main caveat: every rate. No kinetic constant
  in this module was measured on DPAn-3 or on 14(S)-Hp-DPAn-3. The DHA
  constants are taken unchanged on the argument that the substrate differs
  by one double bond remote from the 14 position and that Deng et al. found
  arachidonate and DHA equally efficient at this site despite a larger
  difference. That argument is reasonable and it is still an assumption;
  a measured efficiency for DPAn-3 is the first thing to put in.
- Assumed: the same 81/19 split between the 14(S) peroxide and minor
  isomers, the same GPX1 coefficient, the same EPHX2 midpoint and the same
  opening rate. Also assumed, following both neighbours: competent
  iron-loaded enzyme, buffered water, and lumped acyl species.
- Free DPAn-3 acid starts empty and has no modelled source, exactly as
  free DHA does in l11_alox12. The cell carries n-3 docosapentaenoate only
  as the CoA ester, in l10_elovl2 and l03_dpa_n3_entry, and l11_alox12 is
  explicit that an acyl-CoA or a phospholipid is not free acid. Release
  from the sn-2 position is not modelled anywhere here, so this route is a
  conditional pulse like the ALOX12 cohort itself, and the acid pool is
  declared, started at zero and given its policy in this file, its owner.

One thing this cannot express, with the fix
PlateletLipoxygenase and MaresinEpoxideRoute each take a single competitor
at the shared site, so arachidonate and DHA exclude each other mutually but
a third acid cannot join that denominator. This branch is written against
arachidonate, the same choice the DHA branch made, which means the n-3 rate
does not see DHA and neither neighbour sees DPAn-3. The error is in the
permissive direction, all three branches slightly too fast when all three
acids are present, and the fix is to let the competitor field take the sum
of the rival acids, a one-expression change in each owner's class. It is
left to those owners because the field is theirs and because the summed
form changes the default of two branches that are already in use.

Material
One C22:5 chain is counted once across the acid, the two peroxide pools,
the alcohol, the epoxide and both opened products, as l10_alox12_maresin
counts its DHA chain. Each oxygenation spends one O2, each reduction two
GSH for one GSSG, and the hydrolase and the opening conserve the backbone.

Comparison, once execution returns: supply free DPAn-3 at a fixed ALOX12
cohort and follow the n-3 peroxide, alcohol, epoxide and diol beside the
DHA series and 12S-HPETE, with GSH and O2 shared. Then supply both acids
together: the shared cofactors should couple the two series even though the
site competition between them is not yet written.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_ephx2 import active as ephx2
from runs.contributions.l06_alox15 import gpx1, gsh, gssg, oxygen
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_alox12_maresin import MaresinEpoxideRoute
from runs.contributions.l11_alox12 import acid as arachidonate, enzyme as alox12
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DpaNThreeRoute(MaresinEpoxideRoute):
    source = (
        "Reactome R-HSA-9026007 and R-HSA-9026006; Dalli, Colas and "
        "Serhan, Sci Rep 3, 1940 (2013), PMID 23736886, for the DPAn-3 "
        "maresin series at the 12-LOX site. Every rate is borrowed from "
        "l10_alox12_maresin's DHA measurements and none was measured on "
        "DPAn-3 or its 14(S) peroxide; the transfer rests on the extra "
        "double bond being remote from the 14 position and on Deng et al. "
        "finding arachidonate and DHA equally efficient here. The parent's "
        "citations, scales, product split, allosteric term, GPX1 "
        "coefficient and hydrolase midpoint all apply unchanged, so the "
        "equation has one definition in this cell."
    )


# The free acid, declared and started here with its policy, and the n-3
# counterparts of each DHA intermediate. Every enzyme, cofactor and the
# oxygen come from their own owners and keep their supply and loss there.
acid = cell.stock(cytosol, "free_docosapentaenoate_n3", U)
peroxide = cell.stock(cytosol, "free_14s_hp_dpa_n3", U)
minor = cell.stock(cytosol, "alox12_minor_hp_dpa_n3_isomers", U)
alcohol = cell.stock(cytosol, "free_14s_h_dpa_n3", U)
epoxide = cell.stock(cytosol, "epoxy_13_14_dpa_n3", U)
diol = cell.stock(cytosol, "maresin_1_n3_dpa_13_14_diol", U)
opened = cell.stock(cytosol, "dpa_n3_7_14_diol_isomers", U)
parts: tuple[Component, ...] = (
    DpaNThreeRoute(
        enzyme=alox12, competitor=arachidonate, gas=oxygen, acid=acid, peroxide=peroxide,
        minor=minor, alcohol=alcohol, epoxide=epoxide, reductase=gpx1, reduced=gsh,
        oxidized=gssg, hydrolase=ephx2, diol=diol, opened=opened,
    ).named("l06b_dpa_n3_maresin_route"),
    # Policies for later co-users of the two branch points, as the DHA
    # route declares for its own peroxide and epoxide.
    Access(pool=acid).named("l06b_free_dpa_n3_access"),
    Access(pool=peroxide).named("l06b_14s_hp_dpa_n3_access"),
    Access(pool=epoxide).named("l06b_epoxy_13_14_dpa_n3_access"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (acid, peroxide, minor, alcohol, epoxide, diol, opened)
}
