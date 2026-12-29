"""Q13459. PMID 11901422 supports filament motor activity.
PMID 33268376 links motor-dependent local Myo9b accumulation to
Rho inhibition in macrophage-like cells. Transfer direction to an
optional human cortical pulse. Treat membrane RhoA as accessible
at the edge. Compare DIAPH1 polymerization and ROCK2 activity with
matched motor supply and differing track access.

One effective ATP cycle for arrival without resolving individual
steps. Count motor in free and cortical forms, RhoA in both nucleotide
states and phosphate released by each distinct hydrolysis. Filament
reports track availability and remains available to other proteins.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.destinations import filament
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l05_ggtase import membrane
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CorticalGap(Component):
    source = __doc__
    tracks: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Borrow l12_myo1a unit-ATP recruitment and release, plus
    # l02_arhgap18 hydrolysis at 1/T per unit localized GAP.
    limit = parameter(2 / T, nonnegative=True)
    access = share(motor, capacity=limit * motor, grant=proportional)
    travel = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.4 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    arrive = cycle(rate=travel * motor * tracks * atp,
                   per_cycle=[move(1, motor, local), move(1, atp, adp), form(1, pi)])
    release = flow(source=local, target=motor, rate=escape * local)
    reset = cycle(rate=activity * local * active,
                  per_cycle=[move(1, active, basal), form(1, pi)], publish_extent=True)


motor = cell.stock(cytosol, "available_myo9b", U)
local = cell.stock(cytosol, "cortical_myo9b", U)
parts: tuple[Component, ...] = (
    CorticalGap(tracks=filament, motor=motor, local=local, active=signal, basal=membrane,
                atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(motor, 0 * U / T, source="Optional motor pulse only."),
    degradation(motor, 0.1 / T, source="Borrow free MYO1C lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {motor: 0 * U, local: 0 * U}
