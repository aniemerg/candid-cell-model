"""Where the methylated histamine goes, and whose flavin it borrows.

R-HSA-175993, "HNMT transfers CH3 group from AdoMet to Hist", in Histidine
catabolism. That reaction is already here: l08_hdc runs HDC and HNMT in one
component, making histamine from histidine and methylating it to
tele-methylhistamine with SAM, and it states where it stops, "Ignore
histamine export and storage." What it does not say is that its product
stops too. tele-methylhistamine is formed and nothing in this cell touches
it, so the methyl group, the histidine backbone and the SAM spent on it all
end in a pool with no exit. This adds the two steps that clear it, which is
the question the claim asks about the product's next use.

The question as asked. What limits the methylation above is SAM and the
HNMT cohort, both already there; what limits the clearance added here is
the shared MAO-B holoenzyme and, through it, oxygen. The limit is a real
competition and not a formality: l05_phenethylamine owns the only MAO-B
cohort in this cell and uses it on phenethylamine, so the two amines now
contend for the same resting flavin under the ceiling that module's own
component declares. Reoxidation of the reduced flavin stays with that
module, its one owner, so both substrates depend on one O2-driven recovery
and each peroxide it makes goes to the shared cytosolic pool that catalase
and PRDX5 read.

How it affects the next use: the aldehyde is not an endpoint either. ALDH1A1
oxidises it to methylimidazoleacetate with NAD+, the same cohort and the
same cofactors l10_phenylacetate uses for phenylacetaldehyde, so the second
step draws on the shared NAD+ pool and competes there as well. The route
is then complete in the sense that matters for a balance: one histidine
enters as histamine, carries one methyl group, and leaves as an acid that
nothing further consumes, with the carbon, the nitrogen released as
ammonium, the peroxide and the NADH all accounted into shared pools.

Evidence
- The event's references include PMID 11566133, the human HNMT structures
  and kinetics that l08_hdc already cites for the methylation itself.
- The clearance route added here is the textbook one for the N-methylated
  product: monoamine oxidase B oxidises tele-methylhistamine to the
  corresponding aldehyde, which aldehyde dehydrogenase takes to
  methylimidazoleacetate. MAO-B rather than MAO-A is the assignment this
  cell already makes for a non-serotonin amine, in l05_phenethylamine,
  whose trace-amine review source supports preferential MAO-B turnover,
  and l10_maoa deliberately restricts its own cohort to serotonin,
  "without inferring turnover of the RHAG methylamine tracer".
- l10_maoa owns the two half-reaction form, the flavin redox states and
  their scales; l05_phenethylamine owns the MAO-B cohort and its ceiling;
  l10_aldh1a1 owns the aldehyde oxidation equation, its NAD+ midpoint of
  0.048 U and the ALDH1A1 cohort; l10_phenylacetate established that a
  second, non-retinal aldehyde may use that cohort and equation.

Measured, borrowed, assumed
- Measured, in this cell's sense: the identity of both steps and the
  assignment of the first to MAO-B.
- Borrowed: l10_maoa's 1/(U T) reductive half-reaction coefficient, used
  unchanged so that the two MAO-B substrates differ only in amount and not
  in a fitted preference; the whole ALDH1A1 equation with its inherited
  NAD+ midpoint; l10_phenylacetate's 0.55 U aldehyde midpoint, taken for
  an aromatic aldehyde of comparable size because no value for
  methylimidazole acetaldehyde is carried here.
- Assumed, and worth stating plainly: that MAO-B treats this amine like
  phenethylamine. The enzyme's substrate preferences are real and
  measured in the literature, but no comparative constant is in this cell,
  and l10_maoa's form has no Michaelis term to put one in, so equality is
  the neutral choice rather than a claim. A measured MAO-B constant for
  tele-methylhistamine, and the Michaelis form to hold it, are the first
  refinements.
- Owned by others and not touched: reoxidation of the reduced MAO-B
  flavin, its supply and loss, the ALDH1A1 cohort's supply and loss, and
  the ceilings on the flavin, on NAD+ and on the peroxide pool. This
  module declares no enzyme and no supply or loss at all.
- Not attempted: export of either amine or the acid, and any receptor
  action of histamine, which l08_hdc also leaves out.

Material
One backbone is counted once from tele-methylhistamine through the
aldehyde to the acid. The first step spends one resting flavin and one
amine and returns one reduced flavin, one aldehyde and one ammonium; the
flavin returns to resting through the reoxidation l05_phenethylamine owns,
which spends one O2 and yields one peroxide, so this route's oxygen cost
and peroxide output appear there and are not double counted here. The
second step spends one NAD+ for one NADH. The enzymes are retained.
Both new pools start at zero, and the route is silent until l08_hdc's
histamine branch is given histidine.

Comparison, once execution returns: supply histidine with the HDC and HNMT
cohorts of l08_hdc and a MAO-B cohort from l05_phenethylamine, and follow
histamine, tele-methylhistamine, the aldehyde, the acid, SAM and SAH, the
ammonium, the peroxide and NADH. Then add phenethylamine and watch the
methylhistamine clear more slowly as the flavin is shared, which is the
competition this module creates. Count one methyl group and one backbone
through every state.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_phenethylamine import reduced, resting
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_hdc import product as methylhistamine
from runs.contributions.l10_aldh1a1 import RetinalOxidationA1, active as aldh1a1
from runs.contributions.l10_maoa import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MethylamineDeamination(Component):
    source = (
        "The reductive half-reaction only, on the shared MAO-B flavin that "
        "l05_phenethylamine owns. Reoxidation stays with that module, its "
        "one owner, so the two substrates share one O2-driven recovery and "
        "one peroxide output. Borrow l10_maoa's 1/(U T) coefficient "
        "unchanged: no comparative MAO-B constant for this amine is "
        "carried here and that form has no Michaelis term to hold one, so "
        "equal treatment of the two amines is the neutral choice, not a "
        "measured preference. Rapid imine hydrolysis assumed and water and "
        "protons buffered, as in l10_maoa."
    )
    resting: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    amine: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    reduction = parameter(1 / (U * T), nonnegative=True)
    deaminate = cycle(
        rate=reduction * resting * amine,
        per_cycle=[spend(1, resting), spend(1, amine), form(1, reduced),
                   form(1, aldehyde), form(1, nitrogen)],
        publish_extent=True,
    )


class ImidazoleAldehydeOxidation(RetinalOxidationA1):
    source = (
        "Reuse l10_aldh1a1's equation, its inherited 0.048 U NAD+ midpoint "
        "and the ALDH1A1 cohort, as l10_phenylacetate does for a second, "
        "non-retinal aldehyde. Borrow that module's 0.55 U aldehyde "
        "midpoint for an aromatic aldehyde of comparable size; no constant "
        "for methylimidazole acetaldehyde is carried here, so this is an "
        "analogy and not a transfer. Water and protons buffered."
    )


# Two new stocks on the way out. Every enzyme, cofactor and ceiling this
# route uses belongs to another owner and stays there.
aldehyde = cell.stock(cytosol, "methylimidazole_acetaldehyde", U)
acid = cell.stock(cytosol, "methylimidazoleacetate", U)
parts: tuple[Component, ...] = (
    MethylamineDeamination(resting=resting, reduced=reduced, amine=methylhistamine,
                           aldehyde=aldehyde,
                           nitrogen=ammonium).named("l06b_methylhistamine_deamination"),
    ImidazoleAldehydeOxidation(enzyme=aldh1a1, aldehyde=aldehyde, acid=acid, nad=nad,
                               nadh=nadh, km=0.55 * U).named("l06b_imidazole_acetaldehyde_oxidation"),
)
start: dict[Stock, Quantity] = {aldehyde: 0 * U, acid: 0 * U}
