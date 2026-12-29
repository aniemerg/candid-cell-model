"""UP-Q9UII2. IF1 keeps ATP synthase from running backwards.

UniProt Q9UII2 function: ATP5IF1 is required to avoid the consumption
of cellular ATP when the F(1)F(o)-ATP synthase acts as an ATP
hydrolase, with ATPase binding IDA from PMID 15528193 and negative
regulation annotations from PMIDs 35926043 and 12110673.

l10_respiration runs the synthase forward only and says so: reverse
flux is omitted there. With no hydrolase mode, the inhibitor had
nothing to act on, and a cell whose drive collapses kept its ATP
regardless. Here the same rotors also run in reverse, spending three
ATP to return eight drive equivalents, and free IF1 blocks that mode.

The reverse rate is written so that it matters only when the drive is
low: it carries the same per-rotor activity as the forward direction
but reads matrix ATP instead of ADP, phosphate and drive, so at the
resting drive the forward direction dominates by the drive term while
the reverse one does not vanish. IF1 divides the reverse rate alone,
as the inhibitor is reported to act on the hydrolase direction.

Another component sees the gradient defended at the cost of ATP when
IF1 is absent: the reverse mode then returns drive that the carriers
of calcium, zinc, magnesium and potassium and the uncoupling proteins
spend, and matrix ATP falls for the ADP/ATP exchange, the kinases and
the proteases. With IF1 at its resting unit pool the reverse mode is
nearly shut, so the default cell keeps the behaviour l10_respiration
had.

Limits. Both the reverse coefficient and the inhibitor midpoint are
assumed; nothing read gives either. The pH and voltage dependence of
IF1 binding, which makes the real inhibitor act only when the membrane
depolarizes, is not resolved: here it blocks at any drive.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_respiration import active_v, dimer, gradient, phosphate, row
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReverseRotation(Component):
    source = (
        "PMID 15528193 for the inhibited direction; no rate is read. "
        "Assume the 0.01/(U^3 T) per-rotor activity of the forward "
        "rotation in l10_respiration, taken as third order in matrix "
        "ATP so that the three nucleotides it spends appear as the "
        "three partners the forward direction reads, and "
        "a 1 U IF1 midpoint, so a unit inhibitor pool halves the "
        "reverse mode and ten units nearly stop it. Three ATP give back "
        "eight drive equivalents and three ADP and phosphate, the same "
        "bookkeeping the forward direction uses. Water is buffered."
    )
    active: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    row: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    activity = parameter(0.01 / (U * U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    hydrolyse = cycle(
        rate=activity * (active + 2 * dimer + 4 * row) * atp * atp * atp
             * half / (half + inhibitor),
        per_cycle=[spend(3, atp), form(3, adp), form(3, phosphate), form(8, drive)],
        publish_extent=True,
    )


inhibitor = cell.stock(matrix, "free_atp5if1", U)
parts: tuple[Component, ...] = (
    ReverseRotation(active=active_v, dimer=dimer, row=row, inhibitor=inhibitor, drive=gradient,
                    phosphate=phosphate, adp=adp_m, atp=atp_m).named("l03_atp_synthase_reverse"),
    synthesis(inhibitor, 0.05 * U / T, source="Assume balanced matrix delivery at 1 U free inhibitor."),
    degradation(inhibitor, 0.05 / T, source="Assume the 20 T lifetime of other matrix regulators. No ATP5IF1 row in the hepatocyte tables."),
)
# The rotor pools keep their shares in l10_respiration, matrix ATP and ADP
# their owners in l10_exchange and the drive its share in l03_uniporter.
# Illustrative: lower IF1 with the respiratory chain inhibited and compare
# matrix ATP with the drive left for the carriers.
start: dict[Stock, Quantity] = {inhibitor: 1 * U}
