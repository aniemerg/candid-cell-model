"""Q15746 GO:0004687. PMID 16201970 supports Ca/CaM-dependent
LC20 Ser19 phosphorylation. PMID 16618116 reports near-full steady
ATPase activity of singly phosphorylated smooth muscle HMM. Count one
activation per dimer and pool the two heads for motor demand. Short
pulse before appreciable dephosphorylation, second-site use or loss.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LightChainKinase(Component):
    source = (
        "Assume buffered calmodulin in rapid equilibrium, half activation "
        "at the cardiac gate reference 1 U free calcium. Set maximal "
        "unit-input kinase hazard to the cardiac opening scale 1/T."
    )
    enzyme: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(
        rate=transfer * enzyme * resting * atp * ca / (ca + 1 * U),
        per_cycle=[spend(1, resting), spend(1, atp), form(1, active), form(1, adp)],
        publish_extent=True,
    )


class SmoothMotor(Component):
    """Retired placeholder, kept for reference and no longer composed.

    This stood in for the smooth actomyosin ATPase while no module owned
    that cycle, and its own note says what it absorbed: it buffered actin,
    so a phospho-RLC dimer spent ATP without ever touching a filament.
    runs.contributions.l12_myh11_crossbridge now owns the process, attaches
    the same `active` dimer to the shared ACTB filament cohort, withholds
    and returns the subunit, and spends one ATP per detachment. Composing
    both would count the same hydrolysis twice, so this one is out of
    `parts` below. The class is left here so the substitution is visible
    and so the buffered form stays available as a limiting case.
    """

    source = "Buffer actin and water. Assume one ATP per head per T at unit ATP."
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=activity * active * atp,
        per_cycle=[spend(1, atp), form(1, adp), form(1, phosphate)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "competent_smooth_mylk", U)
resting = cell.stock(cytosol, "unmodified_smooth_myosin_dimer", U)
active = cell.stock(cytosol, "smooth_myosin_one_p_rlc", U)
kinase = LightChainKinase(enzyme=enzyme, ca=calcium, resting=resting, active=active, atp=atp_c, adp=adp_c)
# Built but not composed: the ATPase it stood for is owned by
# runs.contributions.l12_myh11_crossbridge, which runs it on real actin.
motor = SmoothMotor(active=active, atp=atp_c, adp=adp_c, phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    kinase,
    synthesis(enzyme, 0.05 * U / T, source="Match turnover at unit MYLK."),
    degradation(enzyme, 0.05 / T, source="Assume kinase renewal over 20 T."),
)
# At 1 U resting dimer compare equal ATP and Ca pulses with kinase
# present or absent. Resting + active is fixed, except that attached
# cross-bridges in l12_myh11_crossbridge hold part of `active`, so count
# that state in the dimer total. ADP formed here equals new active dimers;
# the phosphate of the working cycle is now released by that module.
start: dict[Stock, Quantity] = {enzyme: 1 * U, resting: 0 * U, active: 0 * U}
