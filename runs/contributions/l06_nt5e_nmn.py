"""R-HSA-8940074, NT5E hydrolyses NMN. ENPP5 already cleaves outside
NAD to outside NMN (l10_enpp5) and that NMN had nowhere to go, while
the cell's riboside salvage (NMRK1 in l03_nqo2, NMRK2 in l10_nmrk2)
starts from cytosolic nicotinamide riboside with no outside source.
NT5E is the step between them: it takes the phosphate off outside NMN,
leaving the riboside, which ENT1 carries in.

What limits the step: outside NMN, set by ENPP5 on the outside NAD
pool, and the surface NT5E sites of l10_nt5e, which AMP, dTMP, IMP,
CMP, GMP and FAD also occupy. How that changes the next use of the
product: NMN cannot cross the membrane, while the riboside can, so this
cut is what lets extracellular NAD reach the cytosolic pool at all;
once inside, the riboside is phosphorylated back to NMN by NMRK1 or
NMRK2 and adenylylated to NAD by NMNAT2 or NMNAT3, so the phosphate is
spent again. The released phosphate joins the outside pool PLPP3 fills.

Approximation to replace: this reaction reads the NT5E sites but does
not enter the competitive denominator of l10_nt5e, which shares them
among its own substrates, so the NMN rate here is overstated when those
are abundant. Fixing it means extending that module's rate law.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l03_nqo2 import nr
from runs.contributions.l09_ada2 import carrier
from runs.contributions.l09_turnover import Access
from runs.contributions.l05_nt5e_nmn import riboside as outside


class RibosideTransport(Component):
    source = (
        "R-HSA-8940074 supports the riboside route into cells. Borrow "
        "the l08_ent1 symmetric 1/(U T) coefficient per carrier and "
        "0.04 U midpoint. Competition with other ENT1 substrates is "
        "unresolved in this approximation."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    half = parameter(0.04 * U, within=(0.001, 1000))
    coefficient = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=outside, target=inside,
                 rate=coefficient * sites * outside / (1 + (outside + inside) / half),
                 publish_total=True)
    leave = flow(source=inside, target=outside,
                 rate=coefficient * sites * inside / (1 + (outside + inside) / half),
                 publish_total=True)


# Owned here: outside nicotinamide riboside, which the cut fills and the
# carrier moves both ways, so it carries its policy here. Outside NMN
# keeps l10_enpp5, the NT5E sites keep l10_nt5e, the ENT1 carrier keeps
# l09_ada2, cytosolic riboside keeps l03_nqo2 and outside phosphate
# keeps l06_plpp3.
parts: tuple[Component, ...] = (
    # NMN cleavage is owned by l05_nt5e_nmn, using the measured Km and
    # shared CD73 sites. This module owns only the reversible transport.
    RibosideTransport(outside=outside, inside=nr, sites=carrier).named("l06_riboside_transport"),
    Access(pool=outside).named("l06_outside_riboside_access"),
)
start: dict[Stock, Quantity] = {}
