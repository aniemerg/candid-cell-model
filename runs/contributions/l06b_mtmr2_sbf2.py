"""The MTMR2:SBF2 tetramer, and what it costs RAB21 to build one.

R-HSA-6809944, "PI(3,5)P2 is dephosphorylated to PI5P by the MTMR2:SBF2
tetramer", names MTMR2 Q13614 and SBF2 Q86WG5 as the catalyst group and
the stoichiometry in its own title. Both proteins are in this cell and
neither knows about the other. l11_mtmr2 runs the conversion with a
monomeric MTMR2 whose activity is raised by the fractional occupancy of
MTMR5, the other pseudophosphatase partner, and says nothing of SBF2.
l11_sbf2 supplies an active endosomal SBF2 cohort and uses it only for its
second job, exchanging nucleotide on RAB21 to move VAMP8. This builds the
named catalyst from those two pools.

The question in two parts. Enzyme and form: not MTMR2 but a 2:2 complex of
MTMR2 with the catalytically dead SBF2, which is the form the event
annotates and the form whose activity was measured. Downstream, the
product PI5P goes into the late endosomal pool that PIP4K2A, PIP4K2B and
PIP4K2C compete for in l10_pip4k2a, l11_pip4k2b and l11_pip4k2c, each
installing the 4-phosphate; and the tetramer's other branch strips the
l09_spg11 PI3P patch that SPG11's own occupancy and three other
phosphatases draw on under a shared ceiling. So the changed form is
distinguished twice over: by producing a lipid that has somewhere to go,
and by competing for the patch while it does.

The part worth flagging: building this catalyst has a price elsewhere.
SBF2 is one pool with two jobs, and the share policy on it comes from the
RAB21 exchange component itself. Every tetramer holds two SBF2 away from
that exchange, so the same cell cannot maximise MTMR2 activity and RAB21
loading at once, and VAMP8 delivery in l11_sbf2 falls as this complex
forms. That coupling is the reason to build the complex from the existing
pool rather than supply it whole.

Evidence
- Berger, Berger, Schaffitzel, Tersar, Volkmer and Suter, Hum Mol Genet
  15, 569 (2006), the event's reference PMID 16399794, "Multi-level
  regulation of myotubularin-related protein-2 phosphatase activity by
  myotubularin-related protein-13/set-binding factor-2". Measured: the two
  proteins associate through their coiled-coil regions, the complex is a
  2:2 heterotetramer, and MTMR2 phosphatase activity is higher in it.
- l11_mtmr2 carries the conversion, its Q13614 RHEA:39019 annotation, the
  borrowed MTM1 1/T turnover and the 1 U substrate midpoints, and the
  measured MTMR5 gains of 4.6-fold on PI3P and 3.4-fold on PI(3,5)P2
  (PMC153583). Those scales are reused here unchanged.
- l11_sbf2 owns the SBF2 cohort, its supply and its loss, and the shared
  ceiling on it. Nothing of that is duplicated here.

Measured, borrowed, assumed
- Measured: that MTMR2 and SBF2 form a 2:2 complex and that MTMR2 is more
  active in it. The stoichiometry comes from the event and the paper, not
  from an assumption.
- Borrowed: MTMR2's turnover, substrate midpoints and rate form from
  l11_mtmr2; the 10 T complex residence used for the other
  pseudophosphatase pairings in l06b_mtmr9_partner, since both are
  constitutive coiled-coil contacts.
- Borrowed by analogy, and the weakest link here: the gain factors. Berger
  et al. report that activity rises but this module does not carry a
  measured fold for SBF2, so the 4.6 and 3.4 measured for MTMR5, the
  paralogous partner, are reused as the tetramer's saturated gains. MTMR5
  and SBF2 are different proteins and these are the first values to
  replace. They enter as fixed multipliers, not as a second occupancy
  term, because the tetramer is already the fully partnered form; the
  fractional term in l11_mtmr2 still describes its monomeric MTMR2 and the
  two must not be stacked on the same molecule.
- Assumed: a 1/(U³ T) assembly constant, giving 1 U/T at unit subunits on
  this cell's usual unit-input scale. The heterodimer that must precede
  the tetramer is not resolved, so one lumped 2:2 step stands for both
  pairings, the way l07_nr1d1's silencing step lumps paired occupancy with
  corepressor recruitment. A two-step assembly, as in l03_me1_assembly,
  would be the next refinement if an intermediate is ever needed.
- Compartment: the event says plasma membrane. As for the MTMR8 arm, this
  cell has no plasma membrane PI(3,5)P2 and nothing that makes one, so the
  named catalyst is built where both subunits and the substrate already
  are, on the late endosome, and the membrane label is the approximation.

Material
Two MTMR2 and two SBF2 go into each tetramer and all four come back on
dissociation. The tetramer carries no supply and no loss of its own:
assembly is its only source, and both owners retire only their free forms,
so the assembled complex is protected, the same convention l11_mtmr2 and
l11_sbf2 apply to their bound states. Every hydrolysis keeps one PI
backbone and releases one phosphate to the shared cytosolic pool, as in
every myotubularin step here. Both subunit pools start at zero, so the
default cell is unchanged and the branch waits for either cohort.

Change made in another owner's file: l11_mtmr2 now shares its MTMR2 pool.
Retirement there and assembly here both draw on it, and a pool two
components spend needs one policy, declared with the stock. SBF2 needed
none: its RAB21 exchange component already declares the ceiling on it.

Comparison, once execution returns: at fixed MTMR2, raise SBF2 and follow
the tetramer, free SBF2, RAB21-GTP and delivered VAMP8 on one side, and
the PI3P patch, late endosomal PI(3,5)P2 and PI5P on the other. Count each
tetramer as two MTMR2 and two SBF2 in the protein balance. Then repeat at
fixed SBF2 with MTMR5 present, to separate the two partners' gains.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mtmr6 import bis, five, plain
from runs.contributions.l09_spg11 import patch
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_mtmr2 import enzyme as mtmr2
from runs.contributions.l11_sbf2 import gef as sbf2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TetramerAssembly(Component):
    source = (
        "PMID 16399794. The 2:2 stoichiometry and the coiled-coil contact "
        "are measured; the assembly path and its rate are not. Lump both "
        "pairings into one step, assume 1/(U³ T) so unit subunits give "
        "1 U/T, and borrow the 10 T residence used for the other "
        "pseudophosphatase pairings in l06b_mtmr9_partner. Four subunits "
        "in, four out: the complex is protected from the loss its owners "
        "apply to their free forms."
    )
    phosphatase: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    association = parameter(1 / (U * U * U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    assemble = cycle(
        rate=association * phosphatase * phosphatase * partner * partner,
        per_cycle=[spend(2, phosphatase), spend(2, partner), form(1, tetramer)],
        publish_extent=True,
    )
    separate = cycle(
        rate=release * tetramer,
        per_cycle=[spend(1, tetramer), form(2, phosphatase), form(2, partner)],
    )


class TetramerPhosphatase(Component):
    source = (
        "Q13614 RHEA:39019 through l11_mtmr2, whose turnover, 1 U "
        "substrate midpoints and competition between the two substrates "
        "are reused unchanged. Two catalytic MTMR2 per tetramer. The gains "
        "are the saturated 4.6 and 3.4 fold measured for the paralogous "
        "partner MTMR5 (PMC153583), borrowed by analogy because no fold is "
        "carried here for SBF2, and applied as fixed multipliers since the "
        "tetramer is already fully partnered. One phosphate released per "
        "lipid, backbone retained, water buffered."
    )
    enzyme: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    subunits = parameter(2, nonnegative=True)
    mono_gain = parameter(4.6, nonnegative=True)
    pair_gain = parameter(3.4, nonnegative=True)
    _rate = activity * subunits * enzyme / (midpoint + mono + pair)
    clear = cycle(rate=_rate * mono * mono_gain,
                  per_cycle=[move(1, mono, product), form(1, pi)], publish_extent=True)
    convert = cycle(rate=_rate * pair * pair_gain,
                    per_cycle=[move(1, pair, remaining), form(1, pi)], publish_extent=True)


# One new stock, the named catalyst. No supply and no loss: assembly is its
# only source and both subunit owners keep their own.
tetramer = cell.stock(cytosol, "endosomal_mtmr2_sbf2_tetramer", U)
parts: tuple[Component, ...] = (
    TetramerAssembly(phosphatase=mtmr2, partner=sbf2,
                     tetramer=tetramer).named("l06b_mtmr2_sbf2_assembly"),
    TetramerPhosphatase(enzyme=tetramer, mono=patch, pair=bis, product=plain,
                        remaining=five, pi=phosphate_c).named("l06b_mtmr2_sbf2_hydrolysis"),
)
start: dict[Stock, Quantity] = {tetramer: 0 * U}
