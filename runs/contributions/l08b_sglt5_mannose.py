"""The mannose half of the SGLT5 cotransport event, on the existing carrier.

Reactome R-HSA-8876283 (human release 99, Cellular hexose transport) is
"SLC5A10 cotransports Na+ with Man, Fru from extracellular region to cytosol",
with SLC5A10 A0PJK1 as the sole catalyst. Its fructose half is already in the
cell: l08_sglt5 declares the apical cohort `apical_slc5a10_iso1`, owns its
supply and retirement, and moves Na with fructose. That module says in its own
header that it assumes "no competing mannose", so the mannose half of the same
reaction is the distinct missing step, and the RHEA:72907 mannose reaction it
borrowed its 1:1 Na stoichiometry from is the one modelled here. This leg runs
on the same cohort, so the carrier that l08_sglt5 supplies and retires now
carries both named sugars.

What changes over time, and what another component sees. Filtrate mannose
falls, extracellular Na falls and cytosolic Na rises by one per sugar, and the
cytosolic mannose pool l08_gck declares rises. That pool is what hepatic
glucokinase phosphorylates to mannose-6-phosphate in l08_gck, so delivered
mannose becomes M6P, debits one cytosolic ATP there, and feeds the PMM2
substrate that module follows; it is also the pool GLUT1-mediated
`MannoseExchange` equilibrates with `outside_mannose` in the same module, so
mannose taken up against its gradient here can leak back out down the other
route, and the two together set how much the cohort actually retains. The Na
that enters is the same cytosolic sodium the Na/K pump in l10_nak must export
at three per ATP, which is where the energetic cost of concentrative uptake is
accounted for, exactly as for the fructose leg.

Measured. PMID 22212718 (Grempler et al., FEBS Lett 586:248, 2012) is the
event's only reference and the human SGLT5 transport assay; l08_sglt5 takes
its fructose apparent Km of 0.62 mM from it, and it reports mannose as a
substrate of the same sub-millimolar order. Na:sugar stoichiometry 1:1 is from
RHEA:72907, the mannose reaction, as l08_sglt5 already records.

Borrowed, and marked borrowed rather than measured for mannose. The midpoint
here is the sibling leg's 0.62 U at the 1 mM per U scale l08_sglt5 and l08_gck
both use. It stands in for the mannose apparent Km of the same assay until
that figure is read off the primary paper rather than inferred from the
fructose one, and a reader replacing it should change this `km` alone and
leave the fructose leg's untouched. Maximal turnover 0.15/(U*T) per carrier
equivalent is likewise taken from l08_sglt5, which took it from SGLT4 at 3 U
Na, so the two legs saturate on the same scale.

Assumed. Zero voltage, equal effective volumes, rapidly equilibrating sugar
forms, and reversibility: the outward cycle exists so that a collapsed Na
gradient reverses the carrier rather than freezing it, which is what makes the
delivered mannose a real balance and not a one-way source. Both faces of both
sugars would strictly share one substrate site; this leg puts only the two
mannose pools in its denominator, because adding the fructose pools would mean
rewriting l08_sglt5's rate, which has another owner. The consequence is that
mannose and fructose compete here only through the finite shared cohort
amount, which both legs read and retain, and not through a single occupancy
term. Closing that belongs with whoever next touches l08_sglt5.

Compartments and policies. The source pool is declared here as renal proximal
filtrate rather than reusing `outside_mannose` from l08_gck. SGLT5 is apical
in the proximal tubule while that bath is the one GLUT1 faces in the same
module, and reusing it would both put reabsorption and basolateral-style
equilibration in one compartment and add a second spender to a pool whose one
owner gives it no allocation policy. Declaring the filtrate here keeps this
module the only spender of it, so its single declaration, starting amount and
`share(...)` all sit in this file, and no policy is added to any pool that
other components already spend: cytosolic mannose keeps
`cytosolic_mannose_access` in l08_gck, and both sodium pools keep their
`IonAccess` in l10_nak. The cost of the separate compartment is that mannose
reabsorbed here does not deplete the bath GLUT1 sees; a later module that
needs one luminal mannose compartment should take ownership of this pool
rather than declare a third.

What the fixed amount absorbs. No synthesis or degradation is added: the
cohort's optional 0 U/T surface pulse and its 0.1/T retirement stay with their
one owner in l08_sglt5, and it starts empty there, a deliberate zero for the
reference scenario. This leg is therefore conditional on that cohort being
raised at all, as the fructose leg is, and the filtrate likewise starts empty,
so nothing moves until a scenario seeds it.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l08_gck import mannose
from runs.contributions.l08_sglt5 import carrier
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Sglt5Mannose(Component):
    source = (
        "A0PJK1 isoform 1, R-HSA-8876283, PMID 22212718 human SGLT5 assay; "
        "1:1 Na coupling from RHEA:72907. Borrow the 0.62 mM sibling fructose "
        "midpoint of l08_sglt5 at 1 mM/U as the mannose half-point, and its "
        "0.15/(U*T) turnover per carrier equivalent at 3 U Na; neither is a "
        "measured SGLT5 mannose value. Assume zero voltage, equal volumes, "
        "rapidly equilibrating sugar forms and reversal on gradient collapse. "
        "Allow 2/T on the filtrate before rationing, as l08_sglt5 does on its "
        "own bath."
    )
    carrier: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    km = parameter(0.62 * U, within=(0.001, 1000))
    turnover = parameter(0.15 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    # The filtrate is declared and spent only here, so its one policy is here.
    access = share(bath, capacity=ceiling * bath, grant=proportional)
    capacity = turnover * carrier
    # km is never alone in the denominator, so neither pool emptying can
    # divide by zero.
    inward = cycle(rate=capacity * na_o * bath / (bath + cyt + km),
                   per_cycle=[move(1, na_o, na_i), move(1, bath, cyt)], publish_extent=True)
    outward = cycle(rate=capacity * na_i * cyt / (bath + cyt + km),
                    per_cycle=[move(1, na_i, na_o), move(1, cyt, bath)], publish_extent=True)


filtrate = cell.stock(cytosol, "proximal_filtrate_mannose", U)
transport = Sglt5Mannose(
    carrier=carrier, na_o=sodium_out, na_i=sodium_in, bath=filtrate, cyt=mannose,
).named("l08b_sglt5_mannose_cotransport")
parts: tuple[Component, ...] = (transport,)
# An empty filtrate in the reference scenario, not an unknown amount. The
# carrier, both sodium pools and cytosolic mannose keep the starting amounts
# their own owners give them.
start: dict[Stock, Quantity] = {filtrate: 0 * U}
