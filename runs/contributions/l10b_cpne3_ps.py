"""Copine on the membrane: the phospholipid half of calcium-dependent docking.

R-HSA-5333678, "CPNEs bind PL", in Glycerophospholipid biosynthesis, with
CPNE3 (O75131) among the selected proteins and listed as input, output and
catalyst group, which is Reactome's way of saying the protein is carried
through the complex rather than consumed.

What this adds. l01_cpne3 already recruits CPNE3 to HER2 pY1248 in a
calcium-dependent way, but it states the simplification this reaction
removes: "Use rapid, buffered calcium and phospholipid occupancy." The
phospholipid is assumed, so nothing in the cell connects copine to a lipid
that exists, and the amount of membrane lipid cannot affect anything. Here
the C2 domains bind an actual pool: pm_ps, the inner-leaflet
phosphatidylserine that l05_orp6 delivers to the plasma membrane against
PI4P, and that l01_ano3 scrambles to the outer leaflet.

What another component sees. The free partner that becomes limiting is
mobile CPNE3 itself, and the competing reaction is l01_cpne3's own HER2
docking: copine held on bulk PS is copine not at the receptor, so raising
calcium or PM PS lowers the CPNE3-HER2 complex, and with it the trans
phosphorylation that complex performs and the ATP it spends. On the lipid
side, PS taken into the complex is PS that l05_orp6's reverse exchange
cannot return to the ER and that l01_ano3 cannot scramble outward, so both
see the change through the shared pm_ps allocation l05_orp6 declares.
Binding is reversible, so neither partner is lost.

Conditional on cell state. The rate carries calcium explicitly, which is
the point of the reaction: with calcium low, copine stays mobile however
much PS the membrane holds, and both membrane association and the HER2
route it competes with are off. l01_cpne3's own comparison, varying
calcium at matched CPNE3, now moves two calcium-dependent steps at once.

Evidence
- The event's references, both verified at NCBI. PMID 9430674 (Creutz and
  Tomsig et al., J Biol Chem 1998;273:1393-402): the copines, a class of
  C2 domain-containing, calcium-dependent, phospholipid-binding proteins.
  PMID 12440769 (Tomsig and Creutz, Cell Mol Life Sci 2002;59:1467-77): a
  ubiquitous family of Ca2+-dependent phospholipid-binding proteins. Used
  for the molecular form and the calcium requirement, not for a rate.
- PMID 20010870 (Heinrich et al., Oncogene 2010;29:1598-610), verified at
  NCBI and already cited by l01_cpne3: copine-III interacts with ErbB2;
  the calcium-dependent membrane association reported there is the anchor
  for placing this binding in the same cell as that recruitment.
- Phosphatidylserine is the acidic phospholipid chosen because it is the
  inner-leaflet species this cell actually tracks at the plasma membrane
  (l05_orp6's pm_ps), and the one a C2 domain engages there. Copines bind
  acidic phospholipids generally; no claim is made that PS is the only
  species, and no second lipid pool is declared for the others.
- Hepatocyte half-lives for CPNE3, 75.419 and 72.993 h (PMID 29449567),
  are carried in the packet and are not used: l01_cpne3 already states
  they do not calibrate contact kinetics, and no supply or loss is added
  here.

Measured, borrowed, assumed
- Measured: that copine membrane association is calcium-dependent and C2
  domain mediated, and that CPNE3 associates with the membrane in a
  calcium-dependent way (PMID 20010870).
- Borrowed: the 1/(U^2 T) encounter scale this cell uses for a two-partner
  association, as in l05_orp6's own contact exchange, with one linear
  calcium factor against a 1 U reference so the rate stays in U/T.
- Assumed: one PS equivalent per copine, where the two C2 domains could
  engage more; a 0.5/T release, which with the 1/T scales around it leaves
  a substantial mobile fraction rather than draining the pool. No Kd or
  calcium midpoint is used, so the calcium dependence is linear and
  unsaturated here; that and the release rate are the replaceable numbers.
  A measured calcium midpoint would replace the linear factor directly.
- Not attempted: the A domain's protein partners, the other copines of the
  event, and any claim that this membrane pool is the species that docks
  onto HER2. l01_cpne3 keeps its own route from mobile copine; this is a
  competing reservoir, not a step inserted before it.

Change made in another owner's file. l01_cpne3's mobile CPNE3 is now spent
by its HER2 docking and by this binding, so it needs one sharing policy,
declared there with the stock using the Access component already imported
in that file. No import of this module is added there.

Material. One copine and one PS lipid enter the complex and both come back
out of it; nothing is created, destroyed or spent, and calcium is read and
retained. The new stock is the complex itself, starting at zero.

Comparison, once execution returns: with l05_orp6 supplying pm_ps and
l01_cpne3 supplying mobile CPNE3 and marked HER2, raise calcium and follow
mobile copine, the PS-bound complex, the CPNE3-HER2 complex, pm_ps, and
the ATP spent by the docked kinase; then hold calcium and vary pm_ps. Both
should move the receptor complex in the same direction, which the assumed
lipid occupancy could not show.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_cpne3 import copine
from runs.contributions.l05_orp6 import pm_ps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CopineLipidBinding(Component):
    source = (
        "Reactome R-HSA-5333678: the copine C2 domains bind acidic "
        "phospholipid in a calcium-dependent way and the protein is carried "
        "through, not consumed. Calcium read and retained, one PS "
        "equivalent per copine. Borrow the 1/(U^2 T) two-partner encounter "
        "scale of l05_orp6 with a linear calcium factor against a 1 U "
        "reference; no calcium midpoint or Kd is available, so the "
        "dependence is unsaturated and replaceable. Release at 0.5/T is "
        "assumed and leaves a mobile fraction. This removes l01_cpne3's "
        "assumed phospholipid occupancy for the pool that actually exists."
    )
    ca: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    release_rate = parameter(0.5 / T, nonnegative=True)
    engage = cycle(
        rate=encounter * dimer * lipid * ca / (1 * U),
        per_cycle=[spend(1, dimer), spend(1, lipid), form(1, bound)],
        publish_extent=True,
    )
    let_go = cycle(
        rate=release_rate * bound,
        per_cycle=[spend(1, bound), form(1, dimer), form(1, lipid)],
        publish_extent=True,
    )


# One new state: the copine held on inner-leaflet PS. Mobile CPNE3 and its
# starting amount belong to l01_cpne3, pm_ps and its sharing policy to
# l05_orp6, and calcium to l01_cardiac.
anchored = cell.stock(cytosol, "pm_ps_cpne3", U)
parts: tuple[Component, ...] = (
    CopineLipidBinding(ca=calcium, dimer=copine, lipid=pm_ps,
                       bound=anchored).named("l10b_cpne3_ps_binding"),
)
start: dict[Stock, Quantity] = {anchored: 0 * U}
