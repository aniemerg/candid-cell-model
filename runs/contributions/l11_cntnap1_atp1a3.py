"""Caspr1 holds alpha3 Na,K-ATPase cohorts out of the pumping pool.

Which step depends on the assembly, and what competition does: the surface
alpha3-beta1-FXYD6 cohort of l08_atp1a3 is the pump that moves three sodium
out and two potassium in per ATP, and the sodium gradient it maintains is
what the Na-coupled uptake steps in this cell, such as the GlyT2 glycine
uptake compared there, run on. One Caspr1 taken onto a cohort moves it out
of the pumping pool, so pump turnover, the ATP debit and the gradient work
all fall while it is held, and recover on release. That is the competition:
the same cohort cannot be both a Caspr1 partner and a working pump.

Both partners are conserved. Docking moves one cohort and one free Caspr1
into the complex and release returns both, so each complex still holds the
cohort's one alpha3, one beta1 and one FXYD6 together with one Caspr1, and
no pump is created or destroyed here.

Evidence, units and context (U is the model's unit amount, T its unit time):
  * CORUM-11239 names the entry the ATP1B3-CNTNAP1 complex but lists
    accessions ATP1A3 P13637 and CNTNAP1 P78357, with PMID 30792309 and
    GO:0014048 regulation of glutamate secretion. The accession is taken as
    authoritative over the title, so the partner here is the catalytic
    alpha3 subunit, which is the subunit this cell declares; the title's
    beta3 reading is noted and not modeled. The assembly is MEASURED in
    that work; the one-Caspr1-per-cohort ratio is ASSUMED, since the entry
    fixes the partners and not the ratio.
  * Glutamate secretion itself is not modeled: this cell declares no
    glutamate pool, vesicular transporter or release step, so a secretion
    rate here would be a disconnected claim. What is modeled is the
    connected part, pump availability and the sodium and potassium movement
    and ATP use that depend on it, which is also the route by which the
    cited regulation is thought to act. A glutamate pool with one owner is
    what this module should feed next.
  * CNTNAP1 had no pool. This module declares it, its effective supply and
    its loss, and owns all three: an ASSUMED 1 U steady state from 0.1 U/T
    supply against 0.1/T loss, standing in for transcription, translation,
    maturation and turnover, which no Translation here provides for this
    gene. The primary human hepatocyte total of 1.01e+04 copies/cell
    (MEASURED, PMID 35579278, Niu et al. EV2 Tab3 row 4985) is a whole-cell
    total from a tissue that is not the neural context of the cited work;
    ploidy and the surface fraction are unknown, not zero, so it sets the
    order of magnitude only and no amount is read from it.
  * Rates: ASSUMED 1/(U T) association and 0.5/T release, BORROWED from the
    l11_relch tether scales, giving a 2 T mean residence. No affinity is
    reported for this interaction, so both are replaceable; together they
    set what fraction of the alpha3 cohort is withheld at a given Caspr1
    amount, which is the quantity to measure against.
  * Ownership: l08_atp1a3 owns the surface cohort, its pumping cycle and
    its ion and ATP accounting; this module declares only Caspr1 and the
    complex and adds no policy for the cohort it draws on. That cohort now
    has a second draw next to its own cycle; a `share` policy for it, if
    contention matters, belongs to its owner.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_atp1a3 import active as cohort
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CasprContact(Component):
    """Reversible 1:1 contact between free Caspr1 and a pumping cohort.

    The cohort is spent into the complex rather than read, because a held
    pump must stop turning over; release returns it intact.
    """
    source = __doc__
    partner: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=association * partner * pump,
                 per_cycle=[spend(1, partner), move(1, pump, complexed)], publish_extent=True)
    undock = cycle(rate=release * complexed,
                   per_cycle=[move(1, complexed, pump), form(1, partner)], publish_extent=True)


free = cell.stock(cytosol, "surface_free_cntnap1", U)
complexed = cell.stock(cytosol, "cntnap1_atp1a3_atp1b1_fxyd6", U)
parts: tuple[Component, ...] = (
    CasprContact(partner=free, pump=cohort, complexed=complexed).named("l11_cntnap1_atp1a3_contact"),
    # Docking and loss both draw on the free Caspr1 pool.
    Access(pool=free).named("l11_cntnap1_access"),
    synthesis(free, 0.1 * U / T,
              source="Assumed effective CNTNAP1 supply balancing 0.1/T loss at a 1 U surface pool."),
    degradation(free, 0.1 / T,
                source="Assumed 10 T lifetime for free Caspr1. Caspr1 held on a cohort is "
                       "protected, so a docked pump is not lost with its partner."),
)
# Caspr1 starts at its assumed steady state and no cohort is held, so the
# withheld fraction builds up only once alpha3 cohorts are supplied.
start: dict[Stock, Quantity] = {free: 1 * U, complexed: 0 * U}
