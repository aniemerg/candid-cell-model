"""What does KIFBP do for STMN2, and what sees the difference?

Q96EK5 (KIFBP, also KBP or KIAA1279) with Q93045 (STMN2, also SCG10).
PMID 16225668 (Brooks et al. 2005, Am J Hum Genet) identified
inactivating KIFBP variants. PMID 20621975 (Alves et al. 2010, Hum Mol
Genet) found KIFBP partners by yeast two-hybrid, mostly
microtubule-associated proteins including SCG10 and several kinesins,
confirmed the SCG10 interaction, showed that depleting KIFBP in PC12
cells impairs NGF-induced neurite outgrowth, found a genetic
interaction between the two genes in zebrafish, and found no evidence
that KIFBP binds microtubules directly.

The consequence modeled, and why it is not the direct contact. The
reported KIFBP:STMN2 binding alone has no measured molecular
consequence, and the contact itself is contested: Kevenaar et al.
(2016, Curr Biol), which characterized KIFBP as a kinesin inhibitor,
could not detect the association. What is measured, and what is
modeled here, is the transport consequence. PMID 27358458 (Drerup,
Lusk and Nechiporuk 2016, J Neurosci 36:7014-7026, zebrafish lateral
line axons, live imaging) reports that the Kif1B motor and KIFBP
deliver SCG10 into growth cones, that kbp mutant growth cones hold
less SCG10, that the shortfall alters microtubule stability there,
and that overexpressing SCG10 suppresses the axon truncation of those
mutants. So KIFBP is modeled as a required component of a
kinesin-dependent delivery of STMN2 to a distal pool, not as a
stoichiometric STMN2 partner that changes STMN2 activity in place.
The direction of the effect follows the suppression result: delivered
STMN2 is what matters, and withdrawing KIFBP leaves it behind.

What another component sees. The cargo is drawn from the soluble
STMN2 of l01_stmn2, so loading competes directly with that module's
own tubulin trap and with its loss term: KIFBP supply decides how
much STMN2 buffers tubulin proximally and how much does it distally.
Distal STMN2 then traps two tubulin heterodimers each, by the same
capture the l10_stmn1 and l01_stmn2 traps use, so it draws on the
shared l06_ift74 soluble dimer pool and competes with every
polymerizing route in the cell, the l02_akap9 and l12b_smyle
templates included. Each trip also spends one ATP and returns one
phosphate to the shared pools. Both KIFBP and the motor are retained
and returned on delivery, so they are catalytic here and a small
supply can carry many units.

Distal as a pool, not a compartment. The growth cone is represented
as a separate cytosolic pool rather than a new compartment, as the
cell already does for positional cohorts such as the centrosomal
BRSK1 and mobile AKAP450 pools. Distal STMN2 diffuses back to the
soluble pool first-order, so the pool is a reservoir and not a sink,
and no axon length, growth-cone volume or transport distance is
claimed.

Units and provenance. Measured: the KIFBP variants and their
phenotype (PMID 16225668); the partner screen, the confirmed SCG10
interaction, the PC12 outgrowth requirement and the absence of direct
microtubule binding (PMID 20621975); the reduced growth-cone SCG10 in
kbp mutants, the altered microtubule stability and the suppression by
SCG10 overexpression (PMID 27358458). Borrowed: the two-dimer capture
at 1/(U^2 T) and 4 T residence from l10_stmn1, reused by subclass so
the three stathmin traps move together; the 1/(U^2 T) three-partner
loading and the 1/(U T) ATP-coupled transit, with one ATP and one
phosphate per trip, from the l01_armc2 spoke trains; two uses per T
for a shared free pool from l09_turnover. Assumed: one KIFBP, one
motor and one STMN2 per cargo; a 10 T return of distal STMN2; and the
free lifetimes of KIFBP and the motor, taken as the 20 T l01_armc2
uses for free assembly factors. No affinity, copy number, velocity or
run length is taken from any source, and none of the zebrafish
measurements is converted to U or T.

A new motor pool, deliberately. The cell has no KIF1B under that or
any synonym, so one is declared here with its own supply and loss. It
stands for the KIF1B-beta cohort that PMID 27358458 implicates and
carries no other cargo, which is what the fixed pool absorbs: all the
other KIFBP-regulated kinesins, and all of this motor's other cargo,
are left out.

Illustrative comparison, not a prediction. Supply soluble STMN2 and
the motor, then give KIFBP at 0, 0.5 and 1 U and compare distal
STMN2, distal and proximal tubulin pairs, free soluble dimers and
polymer. The zero case stands for the mutant and should hold STMN2
proximally; raising soluble STMN2 in that case stands for the
suppression experiment. Implemented and parse-checked only; not
exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_stmn2 import ScgTrap, free as stmn2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_stmn1 import soluble
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CargoDelivery(Component):
    source = (
        "PMID 27358458 places KIFBP and the Kif1B motor on SCG10 "
        "delivery to growth cones, with no rate, velocity or run "
        "length usable here. Assume one of each per cargo and borrow "
        "the l01_armc2 spoke train scales: 1/(U^2 T) three-partner "
        "loading, 2 T escape before departure, and 1/(U T) "
        "ATP-coupled transit spending one ATP and releasing one "
        "phosphate per trip. KIFBP and the motor are released on "
        "delivery and are therefore catalytic. No claim about which "
        "partner contacts STMN2; PMID 20621975 reports a direct "
        "KIFBP:SCG10 contact and Kevenaar et al. (2016) do not "
        "reproduce it, so the requirement is modeled at the level of "
        "the whole cargo."
    )
    kbp: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=loading * kbp * motor * cargo,
                 per_cycle=[move(1, cargo, loaded), spend(1, kbp), spend(1, motor)],
                 publish_extent=True)
    escape = cycle(rate=off * loaded,
                   per_cycle=[move(1, loaded, cargo), form(1, kbp), form(1, motor)])
    deliver = cycle(rate=transit * loaded * atp, publish_extent=True,
                    per_cycle=[move(1, loaded, delivered), form(1, kbp), form(1, motor),
                               move(1, atp, adp), form(1, pi)])


class DistalReturn(Component):
    source = (
        "Keep the distal pool a reservoir rather than a sink. Assumed "
        "10 T first-order return to the soluble pool, with no "
        "retrograde motor assigned and no axon geometry claimed. "
        "l01_stmn2 keeps the single loss term for STMN2, so none is "
        "added for the distal pool."
    )
    distal: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    diffusion = parameter(0.1 / T, nonnegative=True)
    back = flow(source=distal, target=soluble, rate=diffusion * distal)


class DistalTrap(ScgTrap):
    source = (
        "PMID 27358458 attributes the growth-cone microtubule effect "
        "to the amount of SCG10 there. Reuse the l10_stmn1 and "
        "l01_stmn2 two-dimer capture and 4 T residence unchanged, so "
        "distal STMN2 buffers tubulin exactly as the soluble cohort "
        "does and a revision to that capture reaches all three traps. "
        "Local tubulin is the shared soluble pool; no separate distal "
        "dimer pool is claimed."
    )


kbp = cell.stock(cytosol, "free_kifbp", U)
motor = cell.stock(cytosol, "free_kif1b", U)
loaded = cell.stock(cytosol, "kifbp_kif1b_stmn2_cargo", U)
distal = cell.stock(cytosol, "growth_cone_stmn2", U)
occupied = cell.stock(cytosol, "growth_cone_stmn2_tubulin_pair", U)
states = (kbp, motor, loaded, distal, occupied)
parts: tuple[Component, ...] = (
    # Four of these pools carry more than one claim, so each gets the one
    # policy of its owner: KIFBP and the motor are claimed by loading and by
    # their own loss, the cargo by its escape and its delivery, and distal
    # STMN2 by the trap and the return. Soluble STMN2, soluble tubulin, ATP
    # and phosphate stay with their owners (l01_stmn2, l06_ift74,
    # l10_exchange, l10_nak); no policy for any of them is added here.
    Access(pool=kbp).named("l12b_free_kifbp_access"),
    Access(pool=motor).named("l12b_free_kif1b_access"),
    Access(pool=loaded).named("l12b_kifbp_cargo_access"),
    Access(pool=distal).named("l12b_growth_cone_stmn2_access"),
    CargoDelivery(kbp=kbp, motor=motor, cargo=stmn2, loaded=loaded, delivered=distal,
                  atp=atp_c, adp=adp_c, pi=phosphate_c).named("l12b_kifbp_stmn2_delivery"),
    DistalTrap(dimer=soluble, free=distal, occupied=occupied).named("l12b_growth_cone_stmn2_trap"),
    DistalReturn(distal=distal, soluble=stmn2).named("l12b_growth_cone_stmn2_return"),
    synthesis(kbp, 0 * U / T,
              source="No KIFBP translation in the cell yet. Optional pulse; PMID 20621975 "
                     "reports KIFBP rising through neuronal development, so a run that wants "
                     "the differentiating state supplies it."),
    degradation(kbp, 0.05 / T,
                source="No measured KIFBP half-life. Borrow the 20 T free lifetime l01_armc2 "
                       "uses for free assembly factors. Loaded KIFBP is not retired."),
    synthesis(motor, 0 * U / T, source="No KIF1B translation in the cell yet. Optional pulse."),
    degradation(motor, 0.05 / T,
                source="No measured KIF1B half-life. Borrow the same 20 T free lifetime. "
                       "Loaded motor is not retired."),
)
# Count one STMN2 across soluble (l01_stmn2), cargo, distal and distal pair
# states, two tubulin heterodimers in each occupied pair, and one KIFBP and
# one motor in each cargo.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
