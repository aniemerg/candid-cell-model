"""ABCG4 is a half transporter: the ABCG1 partner it pairs with is what
limits its efflux (R-HSA-1454928, Reactome human release 99, "ABCG4 may
mediate cholesterol efflux").

What the event says and what is already present. The reaction is
CHOL [cytosol] + ATP + H2O -> CHOL [extracellular region] + ADP + Pi,
and its summation gives the limit in its first sentence: ABCG4 is
homologous to the Drosophila white gene product, "which must dimerise
to become functionally active", and is 74% identical to ABCG1 (Engel et
al. 2001, PMID 11606068); Northern blot puts ABCG4 expression in brain
and eye specifically (Oldfield et al. 2002, PMID 12183068). The efflux
itself is already in l06_abcg4 -- ATP-driven exposure of surface
cholesterol then capture by HDL -- and the ABCG1 homodimer route in
l08_abcg1, fed by the LXR element in l04_abcg1_lxr. Neither resolves
the ABCG4 dimer: l06_abcg4 supplies "active_surface_abcg4_complexes"
directly, so its effective 0.05 U/T supply absorbs assembly. This
module adds the partner the event names and the species that pairing
actually produces.

Measured partner. Hegedus and colleagues 2016, "Functional
Cooperativity between ABCG4 and ABCG1 Isoforms", PMID 27228027:
ABCG subfamily members are half transporters with one transmembrane
and one nucleotide-binding domain and a reverse domain topology, so
they have to form functional dimers because the ATP binding and
hydrolysis sites, and the transmembrane domains, are each built from
parts of both monomers. The same work demonstrates that ABCG4 forms
homodimers and also heterodimers with ABCG1 -- with both the
full-length and the short ABCG1 isoform -- while ABCG2 cannot pair
with ABCG4, and that ABCG4 is predominantly at the plasma membrane.
So the partner is specifically ABCG1, not any half transporter. The
two are coexpressed in neurons and astrocytes of the CNS
(PMID 17916878), which is where a heterodimer is available at all.
That the catalytic site is composite is the reason the dimer, not the
monomer, is the unit that hydrolyses ATP here.

What changes over time, and the opposing changes. The optional ABCG4
monomer cohort and the ABCG1 monomer pool of l08_abcg1 pair into a new
surface heterodimer; each pairing removes one of each monomer and makes
one pump. The pump then drives surface cholesterol into an exposed
state at the cost of one ATP, and HDL captures it into the same tracer
pool the other two routes fill, or it relaxes back into the membrane
with no ATP recovered.

What another component sees. The ABCG1 monomer is the scarce one:
every heterodimer formed is an ABCG1 subunit not available to
l08_abcg1's own homodimer, so supplying ABCG4 lowers ABCG1 homodimer
efflux even while raising total efflux -- the cooperativity and the
competition are the same event. Because l04_abcg1_lxr feeds that
monomer from an oxysterol-liganded LXR element, this route is
downstream of sterol sensing as well. On the acceptor side the captured
sterol joins the HDL tracer that LCAT esterifies (l08_lcat) and SR-BI
returns (l11_scarb1), and the surface pool it comes from is the one
ORP2 delivers (l03_osbpl2) and the other two pumps draw on. ATP, ADP
and Pi go through the shared cytosolic pools.

Conditional on cell state. PMID 12183068 restricts ABCG4 to brain and
eye, and the reference cell here is hepatic throughout, so the monomer
supply defaults to zero: no ABCG4 half transporter, hence no
heterodimer, whatever the ABCG1 amount. Raise it to represent a neural
or retinal cohort. This is the codebase's optional-cohort idiom, and it
is also why this module does not change the default run. Zero starting
amounts mean none of these species is present, not an unknown amount.

Measured, borrowed and assumed. Measured here: that the dimer is
obligatory, that ABCG1 is a permitted partner and ABCG2 is not, and
that ABCG4 sits at the plasma membrane (PMID 27228027); that both
transporters efflux cholesterol to HDL-2 and HDL-3 but not to
lipid-poor apoA-I (PMID 15210959, the acceptor restriction l06_abcg4
already honours by using the HDL pool). No rate constant is reported
for any of it. Borrowed: the pairing, exposure, capture and relaxation
coefficients are l08_abcg1's AbcgOne values unchanged (0.5/(U T)
pairing, 0.5/(U**2 T) exposure, 1/(U T) capture, 0.5/T relaxation), and
the sphingomyelin stimulation term with its 1 U midpoint and twofold
ceiling comes from reconstituted human ABCG1 ATPase (PMID 23172659, as
cited there) -- applying it to a heterodimer with one ABCG1 half is an
assumption, since the measurement was on ABCG1 alone. Assumed: one ATP
per exposure even when HDL fails to capture the sterol, the same
bookkeeping l06_abcg4 and l08_abcg1 use; and equal exposure kinetics
for the heterodimer and the two homodimers, which is the simplest
reading of "functional cooperativity" and is the first thing to replace
if a rate for either dimer is measured.

Turnover. Both the monomeric and the dimeric forms are
ubiquitin-proteasome substrates: silencing HUWE1 and NEDD4-1 raises
monomeric and dimeric ABCG1 and raises ABCG1-mediated cholesterol
export to HDL (PMID 26296893), and Alix links NEDD4-1 to both ABCG1
and ABCG4 (PMID 31159502). Direction only, no rate, so the monomer and
the heterodimer each get the 0.05/T first-order loss l08_abcg1 assumes
for its dimer; the ligases themselves are not modelled here, so that
coefficient absorbs them. l08_abcg1 keeps the one owner of ABCG1
monomer supply and dimer loss; l06_abcg4 keeps the one owner of its own
complex. This module owns only the ABCG4 monomer's supply and loss and
the heterodimer's loss.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l06_abcg4 import adp_c, atp_c, cargo, hdl, phosphate_c, surface
from runs.contributions.l08_abcg1 import single
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_smpd3 import inside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HeteroPump(Component):
    """One ABCG1 and one ABCG4 half transporter make one working pump.

    A separate class from l08_abcg1's AbcgOne because pairing here
    consumes two different subunits; everything after pairing keeps
    that module's coefficients and its cycle shape, including the
    retained pump and the ATP charge on exposure.
    """

    source = (
        "PMID 27228027: ABCG half transporters must dimerise because "
        "each ATP site and each transmembrane domain is built from "
        "parts of both monomers, and ABCG4 pairs with ABCG1 (both "
        "isoforms) but not with ABCG2. Borrow l08_abcg1 AbcgOne rates "
        "unchanged and its sphingomyelin stimulation of the ATPase "
        "(PMID 23172659, measured on ABCG1 alone). No measured rate "
        "exists for either dimer; equal kinetics are assumed."
    )
    partner: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    source_pool: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    relaxation = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(
        rate=pairing * partner * subunit,
        per_cycle=[spend(1, partner), spend(1, subunit), form(1, pump)],
        publish_extent=True,
    )
    expose = cycle(
        rate=activity * pump * source_pool * atp * (1 + lipid / (1 * U + lipid)),
        per_cycle=[move(1, source_pool, exposed), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    transfer = flow(source=exposed, target=product, rate=capture * exposed * acceptor,
                    publish_total=True)
    relax = flow(source=exposed, target=source_pool, rate=relaxation * exposed)


monomer = cell.stock(cytosol, "available_abcg4", U)
hetero = cell.stock(cytosol, "surface_abcg1_abcg4_dimer", U)
exposed = cell.stock(cytosol, "abcg1_abcg4_exposed_cholesterol", U)
pump = HeteroPump(partner=single, subunit=monomer, pump=hetero, lipid=inside,
                  source_pool=surface, exposed=exposed, acceptor=hdl, product=cargo,
                  atp=atp_c, adp=adp_c, pi=phosphate_c).named("l08_abcg1_abcg4_heteropump")
parts: tuple[Component, ...] = (
    pump,
    Access(pool=exposed).named("l08_abcg1_abcg4_exposed_access"),
    Access(pool=monomer).named("l08_available_abcg4_access"),
    synthesis(monomer, 0 * U / T,
              source="Optional brain or retinal half-transporter cohort. PMID 12183068 "
                     "restricts ABCG4 to brain and eye, so the hepatic reference cell "
                     "gets none; raise it to represent a neural or retinal context."),
    degradation(monomer, 0.05 / T,
                source="PMID 26296893 shows monomeric and dimeric forms are both "
                       "ubiquitin-proteasome substrates, direction only. Borrow the "
                       "l08_abcg1 dimer coefficient, 20 T residence."),
    degradation(hetero, 0.05 / T, source="Same borrow as the ABCG1 homodimer in l08_abcg1."),
)
# Illustrative: at the ORP2 surface pulse and an LXR-induced ABCG1
# monomer, raise the ABCG4 cohort from zero and compare total HDL
# cholesterol against the fall in ABCG1 homodimer and its exposed pool.
# Count each ABCG1 chain once across monomer, homodimer and heterodimer,
# and each sterol once across surface, the three exposed pools and the
# HDL tracer before LCAT esterifies it.
start: dict[Stock, Quantity] = {monomer: 0 * U, hetero: 0 * U, exposed: 0 * U}
