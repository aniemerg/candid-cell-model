"""Bilirubin takes a fatty acid's place on FABP1 between uptake and the ER.

R-HSA-9663511, "BIL binds GSTA1, FABP1", in Heme degradation, with FABP1
P07148 among its inputs and outputs. The cell has the steps on either side
of this one. l01_blvra makes cytosolic bilirubin from biliverdin;
l08_bilirubin brings it in from albumin outside and sends free cytosolic
pigment into the ER for UGT1A1 to glucuronidate. Between those two there is
nothing: the pigment goes straight from the cytosol to the ER as if the
cytosol held no protein that binds it. The classical answer to what holds
it there is ligandin, and one of the two named binders is already in this
cell with a job of its own.

The question in two parts. The free partner that becomes limiting is
apo-FABP1, and the competing reaction is already written: l08_fabp1 buffers
palmitate on the same apo protein, taking two successive ligands, and
l08_fabp1_nuclear and l04_fabp1_ppara carry what loaded FABP1 then does.
Bilirubin bound at that protein is apo-FABP1 withheld from fatty acid
buffering, and fatty acid loading is apo-FABP1 withheld from the pigment,
which is the reciprocal competition this adds; the shared ceiling on the
apo pool, declared inside l08_fabp1's own component, is what makes the two
contend rather than each take what it wants.

The downstream reaction that sees the change is the conjugation itself.
l08_bilirubin moves free cytosolic bilirubin into the ER in proportion to
its amount, so every unit held on FABP1 is a unit not entering that flux,
and the monoglucuronide and diglucuronide fall with it. That is the point
of a cytosolic binder: it is not a sink, it is a buffer that sets how much
free pigment the conjugating enzyme ever sees.

Evidence
- The event's own references, PMID 7372607 and PMID 4980931, are the
  classical liver cytosol binding work behind the ligandin and Z-protein
  assignments; this module does not take a constant from either, and says
  so below rather than attaching a number to a citation it cannot check in
  detail.
- What is used here is the structural fact that FABP1 is a
  single-cavity lipid-binding protein whose site accepts ligands other
  than fatty acids, which l08_fabp1 already carries from PMID 21757748,
  the human apo, intermediate and palmitate-loaded structures. Reciprocal
  occupancy of one cavity follows from that and needs no further
  assumption.
- l08_fabp1 owns the apo pool, its loaded states, its encounter scale and
  the ceiling on all three. l08_bilirubin owns cytosolic bilirubin, its
  ceiling and the route to the ER. l01_blvra owns the pigment's production.
  Nothing of that is redeclared.

Measured, borrowed, assumed
- Measured, in the sense used here: that FABP1 binds bilirubin and that it
  binds fatty acids at one cavity.
- Borrowed: l08_fabp1's 2/(U T) association scale for a soluble carrier,
  the same figure l08_bilirubin uses for albumin, so the intracellular and
  plasma binders are on one scale.
- Assumed, and the value to replace first: a 0.5 U dissociation constant.
  Reported affinities of liver cytosol binders for bilirubin sit in the
  sub-micromolar to low-micromolar range, and l08_bilirubin maps 1 U to
  1 micromolar for this pigment, so 0.5 U is a defensible placeholder in
  that range rather than a transferred measurement. A real constant for
  human FABP1 and bilirubin should replace it.
- Named as a hazard rather than hidden: the two pools this reaction joins
  were calibrated on different scales. l08_bilirubin states 1 micromolar
  per U for bilirubin and albumin; l08_fabp1 states no concentration
  mapping at all and uses a synthetic encounter rate for palmitate. The Kd
  above is therefore in bilirubin's units and the apo amount is in FABP1's,
  and the comparison below is ordinal, not quantitative, until one mapping
  covers both.
- One ligand per protein. FABP1 takes two palmitates in l08_fabp1, through
  two successive additions; nothing here says a second bilirubin can join
  one already bound, so only the single-ligand complex is resolved and the
  doubly occupied state is an unknown, not a zero.
- GSTA1, the other binder the event names, is absent from this cell
  entirely, which is why this module is FABP1 only. Adding it means adding
  the protein, and a GSTA1 that only bound pigment would have no competing
  reaction to lose, since its glutathione transferase activity is not here
  either. Both belong in one module, and the natural place is whichever
  takes up R-HSA-9760128, the AcK-NFE2L2-dependent GSTA1 expression in the
  same packet. When it exists, the pigment should be bound from the same
  cytosolic pool this module reads, with its own site declared there.

Material
One pigment and one protein are conserved through both states and returned
on dissociation; nothing is created or retired here, and neither pool's
supply, loss or ceiling is touched. The complex is a new state of two
things that already exist.

Comparison, once execution returns: supply biliverdin and a UGT1A1 cohort,
then raise apo-FABP1 from zero and follow free cytosolic bilirubin, the
complex, ER bilirubin and both glucuronides. Then add exchangeable
palmitate and watch the pigment come off as the cavity fills, which is the
competition that was not representable before. Count each pigment once
across free, bound, ER and conjugated.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_blvra import bilirubin
from runs.contributions.l08_fabp1 import apo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LigandinBinding(Component):
    source = (
        "Reactome R-HSA-9663511, with PMID 7372607 and PMID 4980931 as its "
        "references for cytosolic pigment binding in liver. Borrow the "
        "2/(U T) soluble-carrier association l08_fabp1 uses for palmitate "
        "and l08_bilirubin for albumin, and assume a 0.5 U dissociation "
        "constant, a placeholder inside the reported sub-micromolar to "
        "low-micromolar range on l08_bilirubin's 1 micromolar per U "
        "mapping, not a transferred value. One pigment per protein: the "
        "doubly occupied state l08_fabp1 resolves for palmitate is left "
        "unresolved here. Protonation and acyl species buffered, as in "
        "both neighbouring modules."
    )
    pigment: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    kd = parameter(0.5 * U, within=(0.0001, 1000))
    capture = cycle(
        rate=association * protein * pigment,
        per_cycle=[move(1, pigment, complexed), spend(1, protein)],
        publish_extent=True,
    )
    release = cycle(
        rate=association * kd * complexed,
        per_cycle=[move(1, complexed, pigment), form(1, protein)],
        publish_extent=True,
    )


# One new stock. The pigment, the protein and both ceilings belong to
# l08_bilirubin, l01_blvra and l08_fabp1 and stay there.
complexed = cell.stock(cytosol, "fabp1_bilirubin", U)
parts: tuple[Component, ...] = (
    LigandinBinding(pigment=bilirubin, protein=apo,
                    complexed=complexed).named("l06b_fabp1_bilirubin_binding"),
)
start: dict[Stock, Quantity] = {complexed: 0 * U}
