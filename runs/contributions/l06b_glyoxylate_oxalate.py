"""The only way oxalate gets made in this cell, instead of only moved.

R-HSA-389862, "Conversion of glyoxylate to oxalate", in Glyoxylate
metabolism and glycine degradation. Three things about this cell made the
reaction worth adding. Cytosolic oxalate exists, in l02_slc26a2, and has
no producer at all: SLC26A2 there and SLC26A6 in l08_slc26a6 exchange it
across the membrane, so the pool is filled only from outside and the cell
cannot make its own. Cytosolic glyoxylate exists, in l10_grhpr, with
exactly one fate, GRHPR reducing it to glycolate. And LDHA exists, in
l03_ldha, translated, assembled into the A4 tetramer and running pyruvate
against lactate. The reaction Reactome names joins all three.

The question in two parts. What limits this step: glyoxylate, and now
genuinely, because GRHPR's reduction to glycolate and this oxidation to
oxalate draw on the same pool under the ceiling it now carries. That
competition is the whole of glyoxylate handling in a cell: reduced to
glycolate it is harmless and re-oxidisable, oxidised to oxalate it is a
dead end. Above the substrate, the LDH-A4 tetramer, shared with the
pyruvate and lactate exchange that is its main job, and NAD+, shared with
everything that reduces it. How it affects the next use of the product:
the oxalate made here goes into the pool SLC26A2 and SLC26A6 exchange, so
for the first time the cell can export oxalate it made rather than only
oxalate it took up, and the transporters' direction now depends on what
this reaction produces.

Evidence
- The event's references, PMID 17669354, PMID 10978532, PMID 18215067 and
  PMID 10777549, on glyoxylate oxidation to oxalate and its handling in
  human cells. The content used is the reaction the event names, with the
  lactate dehydrogenase assignment Reactome makes for it, and the
  NAD+-dependent stoichiometry. No kinetic constant is taken from them.
- l03_ldha owns the A4 tetramer, its translation, its assembly, its
  retirement and the convenience kinetics of its main reaction. The
  tetramer is read here and not consumed, as its own exchange reads it, so
  no second cohort and no second supply or loss is introduced.
- l10_grhpr owns cytosolic glyoxylate and the reduction that until now was
  its only fate; l02_slc26a2 owns the oxalate pool.

Measured, borrowed, assumed
- Measured: that lactate dehydrogenase oxidises glyoxylate to oxalate with
  NAD+, and that this is the route to endogenous oxalate.
- Borrowed: the shared cytosolic NAD+ and NADH pools, and a 1 U substrate
  midpoint, the scale this cell uses throughout for a metabolite whose
  concentration is not converted.
- Assumed: a turnover of 0.2 per tetramer per T, a tenth of the 2/T
  maximal reduction l03_ldha sets for pyruvate. Pyruvate is the
  physiological substrate and glyoxylate a side activity of the same site,
  so the ordering is supported while the factor is not, and it is the
  first value to replace. A measured pair of constants would set how much
  oxalate a given glyoxylate load produces, which is the quantity the
  comparison below is about.
- Simple saturation in glyoxylate and in NAD+ rather than the convenience
  denominator l03_ldha uses for its own reaction: the product inhibition
  terms there were fitted to the pyruvate and lactate pair and nothing
  here justifies transferring them to a different substrate and an
  irreversible product. That is an approximation, and it means this branch
  does not slow as oxalate accumulates, which a real site would.
- Irreversible, as written. Oxalate is not reduced back in this cell and
  no reverse term is added, which matches the dead-end chemistry the
  reaction is known for.
- Left out with a reason: the peroxisomal and mitochondrial routes to the
  same product. AGXT transaminates peroxisomal glyoxylate in l12_agxt and
  HOGA1 makes matrix glyoxylate in l03_hoga1, and those compartments have
  their own glyoxylate pools; whether they feed the cytosolic one is a
  transport question nothing here answers, so no transfer is invented.
  This is the cytosolic route only.

Material
One C2 unit per event: the glyoxylate backbone becomes oxalate and one
NAD+ becomes one NADH in the shared pool, so the oxidation is paid for in
the same currency as every other dehydrogenase step here. The tetramer is
retained.

Change made in another owner's file: l10_grhpr now shares cytosolic
glyoxylate, which its reduction and this oxidation both spend, and a pool
two components spend needs one ceiling, declared with the stock. No import
of this module is added there.

Comparison, once execution returns: supply glyoxylate and follow glycolate,
oxalate, NADH and the oxalate the exchangers then move, with the LDH-A4
cohort present and absent. Then vary GRHPR against the tetramer: the split
between glycolate and oxalate at a given glyoxylate load is the readout,
and it is what this reaction exists to make visible.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_slc26a2 import oxalate
from runs.contributions.l03_ldha import active
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_grhpr import acid as glyoxylate


class GlyoxylateOxidation(Component):
    source = (
        "Reactome R-HSA-389862 with its references PMID 17669354, PMID "
        "10978532, PMID 18215067 and PMID 10777549 on the NAD+-dependent "
        "oxidation of glyoxylate to oxalate by lactate dehydrogenase. "
        "Direction and stoichiometry are measured; no constant is taken. "
        "Assume 0.2/T per tetramer, a tenth of the 2/T maximal reduction "
        "l03_ldha sets for pyruvate, because pyruvate is the physiological "
        "substrate and this a side activity of the same site. Simple "
        "saturation in both substrates at the 1 U scale, not that module's "
        "fitted convenience denominator, which belongs to the pyruvate and "
        "lactate pair. Written irreversibly, as oxalate is not reduced "
        "back here. The tetramer is read and retained; protons and water "
        "buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    turnover = parameter(0.2 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    oxidize = cycle(
        rate=turnover * enzyme * substrate / (half + substrate) * oxidized / (half + oxidized),
        per_cycle=[move(1, substrate, product), move(1, oxidized, reduced)],
        publish_extent=True,
    )


# No new stock: the enzyme, the substrate, the product and both nucleotides
# all belong to l03_ldha, l10_grhpr, l02_slc26a2 and l06_ldh4, and every
# supply, loss and ceiling stays with its owner.
parts: tuple[Component, ...] = (
    GlyoxylateOxidation(enzyme=active, substrate=glyoxylate, product=oxalate, oxidized=nad,
                        reduced=nadh).named("l06b_glyoxylate_to_oxalate"),
)
start: dict[Stock, Quantity] = {}
