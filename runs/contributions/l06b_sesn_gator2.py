"""The leucine sensor that l06_gator left implicit, as a real competitor.

R-HSA-9639287, "SESN1,2 binds L-leucine and dissociates from GATOR2", in
Amino acids regulate mTORC1. Two modules carry its consequences without
carrying it. l06_gator scales GATOR1 GAP activity by an unoccupied sensor
fraction and says what that is: "Use unoccupied sensor fraction to scale
GAP activity via implicit GATOR2", with the Kd from this event's own
reference. l08_castor1 built the explicit version of the same architecture
for the other ligand, CASTOR1 releasing GATOR2 on arginine, and noted what
it left to someone else: "Leucine and KICSTOR still govern the opposite
flux." This is the leucine sensor, built on the GATOR2 pool l08_castor1
declared, so the two sensors now contend for one pool.

The question as asked. The pool depleted is free, sensor-unbound GATOR2:
every sestrin that binds it takes one unit out of the pool CASTOR1 is also
trying to bind, which is the new behaviour here, since until now only one
sensor could deplete it. The released material is the sestrin itself,
which returns to its own cytosolic pool once leucine binds and can capture
GATOR2 again as soon as leucine falls, and the GATOR2 unit, which goes back
to the free pool where it acts again on Rag loading through the gate
l08_castor1 owns. Leucine itself is read and not consumed, as arginine is
in l08_castor1: sensor sites are assumed not to deplete the shared pool.

Evidence
- Wolfson, Chantranupong, Wyant, Gu, Orozco, Shen, Condon, Petri, Gou,
  Scaria, Sabatini and Sabatini, among this event's references as PMID
  26449471: Sestrin2 is a leucine sensor for the mTORC1 pathway, binding
  leucine with a measured Kd near 20 µM and dissociating from GATOR2 when
  it does. Human cells and purified protein. l06_gator already carries
  that number as its 0.2 U half-effect, under its own stated mapping of
  1 U to 100 µM for LAT2 leucine, and that mapping is reused unchanged so
  the two representations stay comparable.
- l08_castor1, from PMID 26972053, owns the GATOR2 pool, the sensor-bound
  state, the docking and release scales and the gate on Rag reloading.
  None of that is redeclared; this module adds a second sensor to the same
  pool and nothing else.
- The packet's copy numbers for the GATOR2 subunits, Niu et al., PMID
  35579278, EV2 Tab3, rows 7911, 9581, 4743 and 8067, span two orders of
  magnitude, from ITFG2 at 4.02e3 to SEC13 at 6.19e5, which is what one
  expects when SEC13 and SEH1L are shared with the nuclear pore and the
  COPII coat and are not GATOR2-specific. That is the reason not to take a
  GATOR2 amount from them, and no starting amount here does: the pool
  keeps the 1 U cohort its owner set, and the sensor cohort matches it, as
  CASTOR1's does.

Measured, borrowed, assumed
- Measured: that sestrin binds leucine, that leucine binding releases it
  from GATOR2, and the 20 µM affinity.
- Borrowed: l08_castor1's 2/(U T) docking, 0.4/T release, one sensor unit
  per GATOR2 unit, and its treatment of the ligand as read and not
  depleted; l06_gator's 100 µM/U leucine mapping and its cytosolic LAT2
  leucine pool.
- Assumed: that SESN1 and SESN2 are one cohort. The event names both;
  SESN2 is the one whose affinity was measured and SESN1 is included by
  similarity, so a single pooled cohort is declared and labelled as both,
  the same choice l08_castor1 made in leaving CASTOR2 out of its cohort.
  Also assumed: one effective leucine site per sensor unit.

What this does not fix, and the exact fix, flagged rather than applied
With this module the leucine dependence of Rag activation exists twice in
the cell. l06_gator still multiplies GATOR1's GAP flux by
0.2 U/(leucine + 0.2 U), the lumped stand-in for precisely this relay, and
the resolved relay now also reaches Rag loading through l08_castor1's gate
on the reload flux, which reads the free GATOR2 this module depletes. Both
say that low leucine inhibits mTORC1, so their magnitudes add.

The resolved mechanism belongs on the GAP flux, not on reload: free GATOR2
inhibits GATOR1, and l08_castor1 says plainly that its gate "does not
assign nucleotide exchange activity to GATOR2" and is phenomenological. The
replacement would be a control on switch.turn_off that divides the absorbed
term out and substitutes the resolved one,

    replace=turn_off.baseline * (leucine + 0.2 * U) / (0.2 * U)
            * half / (half + free)

with the gate on reload retired at the same time. It is not applied here
for one reason, stated so the next author does not have to rediscover it:
the two forms disagree at t=0, where leucine is zero and the lumped term is
therefore 1 while all 1 U of GATOR2 is still free and the resolved term
suppresses the GAP. l06_gator is the Rag and mTORC1 hub for this cell, with
both amino-acid sensors, GATOR1, DEPDC5, KICSTOR, SLC38A9, the RagC arm and
mTORC1 recruitment downstream of it, so changing where its default sits is
a decision that materially affects other contributors, which the brief says
to flag rather than take alone. Everything needed to make it is above.

Material
One sensor and one GATOR2 unit are counted once through both states, and
dissociation returns both intact; nothing is created or retired here, so
neither pool has a supply or a loss of its own and both keep their owners'.
Leucine is read in the cytosol and not spent.

Comparison, once execution returns: at zero arginine, raise cytosolic
leucine from 0 to 1 U and follow free GATOR2, sestrin-bound and
CASTOR1-bound GATOR2, free sestrin, RagA/B-GTP and surface mTORC1. Then
hold leucine and raise arginine, which should free GATOR2 from CASTOR1 and
let sestrin take it instead, the competition that was not there before.
Count GATOR2 once in each of its three states.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_castor1 import free as gator2
from runs.contributions.l11_lat2 import leucine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SestrinCapture(Component):
    source = (
        "PMID 26449471, Sestrin2 leucine Kd about 20 µM, which is 0.2 U "
        "under l06_gator's mapping of 1 U to 100 µM for cytosolic LAT2 "
        "leucine; that is the same number l06_gator uses in its lumped "
        "term. Borrow l08_castor1's 2/(U T) docking and 0.4/T release and "
        "its one-sensor-per-GATOR2-unit counting, so the leucine and "
        "arginine branches differ only in ligand and affinity. One "
        "effective site per sensor unit. Leucine is read in the cytosol "
        "and not depleted by sensing, as arginine is there. Bound sensors "
        "release before rebinding ligand, so no ligand-bound complex is "
        "resolved."
    )
    ligand: Stock = reads_amount(U)
    sensor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    kd = parameter(0.2 * U, within=(0.001, 1000))
    docking = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.4 / T, nonnegative=True)
    capture = cycle(
        rate=docking * sensor * free * kd / (kd + ligand),
        per_cycle=[spend(1, sensor), move(1, free, bound)],
        publish_extent=True,
    )
    detach = cycle(
        rate=release * bound,
        per_cycle=[form(1, sensor), move(1, bound, free)],
    )


# The pooled SESN1/SESN2 cohort and its complex with GATOR2. The GATOR2
# pool itself and its ceiling stay with l08_castor1, which declared them.
sensor = cell.stock(cytosol, "uncomplexed_sestrin", U)
bound = cell.stock(cytosol, "sestrin_gator2", U)
parts: tuple[Component, ...] = (
    SestrinCapture(ligand=leucine, sensor=sensor, free=gator2,
                   bound=bound).named("l06b_sestrin_gator2_capture"),
)
start: dict[Stock, Quantity] = {sensor: 1 * U, bound: 0 * U}
