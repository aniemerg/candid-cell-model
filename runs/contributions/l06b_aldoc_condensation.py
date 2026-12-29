"""Aldolase C already exists in this cell and has never done any chemistry.

R-HSA-71495, "Aldolase tetramers convert GA3P and DHAP to F1,6PP", in
Gluconeogenesis, with ALDOA P04075 and ALDOC P09972 as the catalyst group.
Half of that group is already here and idle. l10_aldoa_return runs the
condensation with ALDOA, completing the reverse leg l10_fbp2 omitted.
l01_aldoc_vatpase declares an aldolase C tetramer pool with its own supply
and its one loss, and uses it for a single moonlighting job, holding the
V-ATPase V1 domain on VO, while saying of that job: "no fructose
bisphosphate dependence is added, following the paper." So the cell has an
aldolase C tetramer that cannot touch fructose bisphosphate. This gives it
the reaction the event names it for.

The question as asked. What limits the step: both trioses, and they are
genuinely limiting here, since DHAP and GA3P start at zero in l10_fbp2's
product-poor pulse and arrive only from the forward cleavage, from ALDOB
fructolysis through l10_aldob_return, or from triose exchange in l12_tpi1,
which is also where their shared ceiling is declared. Above them the
limit is the tetramer, and that is the new part: aldolase C is supplied
and retired on a schedule set by a V-ATPase module, so the amount of
catalyst available to gluconeogenesis now moves with a pool nothing
glycolytic controls. How it affects the next use of the product: the
F1,6BP formed goes into the single cytosolic pool that FBP2 and FBP1
hydrolyse to F6P in l10_fbp2 and l10_fbp1, and that l03_pklr_fbp reads as
the allosteric activator of pyruvate kinase, so condensing trioses here
both pushes gluconeogenesis forward and feeds back on glycolysis.

What another component sees, in both directions: aldolase C is read and
retained by the V-ATPase holding effect and read and retained here, so the
same tetramer serves both. Raising it raises assembled V-ATPase in
l01_aldoc_vatpase and F1,6BP here together, and the comparison that module
proposes, varying available aldolase C at fixed mRAVE, now has a metabolic
readout as well as a structural one. Nothing is withdrawn from either use
by the other, which is correct for a catalyst read without consumption but
is also an approximation: a tetramer bound to the E subunit is not free in
the cytosol, and resolving that would need a bound state in that module,
which owns the contact.

Evidence
- Penhoet and Rutter, J Biol Chem 246, 318 (1971), "Catalytic and
  immunochemical properties of homomeric and heteromeric combinations of
  aldolase subunits". Measured: the A, B and C subunits assemble into
  homo- and heterotetramers and the isozymes differ in their activity
  toward fructose 1,6-bisphosphate, with A the most active on it, C
  intermediate and B low. This is the basis both for treating aldolase C
  as a real catalyst of this reaction and for giving it a lower rate than
  aldolase A.
- Reactome R-HSA-71495 puts ALDOA and ALDOC in one catalyst group for the
  condensation, with PMID 3355497 and PMID 7717389 as its references.
- l10_aldoa_return, from Human-GEM MAR04375, owns the equation, the
  two-C3-for-one-C6 stoichiometry and the illustrative 1 U DHAP*GAP/FBP
  ratio. Its class is reused unchanged so there is one definition of this
  chemistry in the cell, as l10_aldob_return and it already arrange for
  the F1P leg.
- Packet datum, Mathieson et al., PMID 29449567, Data 2 row 189: ALDOA
  half-life 54.4 and 52.3 h in non-dividing primary human hepatocytes, two
  replicates. Read as context only, and deliberately not used. Both
  neighbouring modules already decline this mapping in the same words, no
  hours-to-T mapping exists here, and each isozyme's loss has exactly one
  owner, ALDOA's in l10_fbp2 and ALDOC's in l01_aldoc_vatpase. No supply
  or loss is added by this module and no starting amount is changed.

Measured, borrowed, assumed
- Measured: that aldolase C catalyses this reaction and that it is less
  active on fructose bisphosphate than aldolase A.
- Borrowed: the whole equation, its substrate dependence and its unit
  scale from l10_aldoa_return; the tetramer pool, its supply and its loss
  from l01_aldoc_vatpase; the triose ceiling from l12_tpi1.
- Assumed: half of aldolase A's per-unit rate. The ordering is measured,
  the factor is not; the 1971 activity ratios were taken on purified
  isozymes under conditions this cell cannot convert, so a half is a
  placeholder that keeps A ahead of C, and it is the first value to
  replace.
- The stoichiometry question the packet asks to check, answered honestly:
  the event says tetramers, and these two pools do not count the same
  thing. l01_aldoc_vatpase counts tetramers, which matches the event.
  l10_fbp2's active_aldoa counts active enzyme without resolving the
  oligomer, so its rate is per active unit. The two rates are therefore
  comparable only under the assumption that one active unit there is one
  tetramer, which is what the factor above assumes and which is recorded
  here rather than hidden. Resolving aldolase A into subunits, and with it
  the A/C heterotetramers that Penhoet and Rutter measured in vivo, needs
  a subunit pool its owner does not provide and is the next refinement.
- Not attempted: the forward cleavage of F1,6BP by aldolase C. It belongs
  with the forward leg in l10_fbp2, whose HexosePartition component
  declares the allocation policy for the bisphosphate pool inside itself,
  so a second instance for aldolase C would declare a second policy on the
  same pool. An extra pair of cycles reading a second enzyme stock belongs
  in that component, and only its owner can add them.

Material
Two C3 phosphates in, one C6 bisphosphate out, as in the ALDOA leg, with
both trioses drawn under the ceiling l12_tpi1 declares, so this
condensation contends with GAPDH, GPD1 and the ALDOA leg for them. The
catalyst is retained and nothing is created or retired here. Aldolase C
starts at zero in its owner's cohort, so the default cell is unchanged and
this branch waits for an aldolase C pulse, which is exactly the comparison
that module was written to run.

Comparison, once execution returns: supply trioses, then raise available
aldolase C from zero at fixed ALDOA and follow F1,6BP, F6P, the trioses,
FBP-bound PKLR sites and assembled V-ATPase together. The second readout
is the point: one pulse should move a metabolic flux and a pump at once.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_aldoc_vatpase import aldoc
from runs.contributions.l10_aldoa_return import AldolaseCondensation
from runs.contributions.l10_fbp2 import dhap, fbp, gap


class AldolaseCCondensation(AldolaseCondensation):
    source = (
        "Reactome R-HSA-71495 puts ALDOC P09972 in the catalyst group with "
        "ALDOA. Penhoet and Rutter, J Biol Chem 246, 318 (1971), measured "
        "that the C isozyme is active on fructose 1,6-bisphosphate but "
        "less so than A. Reuse l10_aldoa_return's equation and stoichiometry "
        "unchanged and assume half its per-unit rate, an ordering that is "
        "measured with a factor that is not. The enzyme pool is counted in "
        "tetramers by its owner, l01_aldoc_vatpase, which matches the "
        "event's stoichiometry; comparing it with ALDOA's unresolved active "
        "units assumes one such unit is one tetramer. The catalyst is read "
        "and retained, and its one supply and one loss stay with its owner."
    )


# No new stock: the enzyme, both trioses and the product all belong to
# other owners, and so do every supply, loss and ceiling involved.
parts: tuple[Component, ...] = (
    AldolaseCCondensation(enzyme=aldoc, ketone=dhap, aldehyde=gap, hexose=fbp,
                          activity=0.25 / (U * U * T)).named("l06b_aldoc_condensation"),
)
start: dict[Stock, Quantity] = {}
