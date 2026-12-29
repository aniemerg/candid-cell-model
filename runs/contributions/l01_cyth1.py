"""Partition membrane-localized cytohesin-1 between ARF5 and ARF6.

Q15438, PMID 10652308 and PMC25450 motivate Arf exchange and
phosphoinositide recruitment. Choose a PIP3-responsive cohort with
access to both surface switches. Use one effective lipid per recruited
GEF, competing with ARAP2. Assume rapid encounter with mobile ARF6-GDP.
Keep IQSEC1 and the existing GAP routes, including the buffered ARF5
reset. Resolve nucleotides during CYTH1 exchange only.

Compare beta1 uptake and ARF6-dependent trafficking with fixed GEF
and varying ARF5 input. Both exchange extents spend one GTP and release
one GDP per event. Count recruited GEF in the lipid balance
and each switch separately in free and effector-bound states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_arap2 import active, mobile
from runs.contributions.l06_tek import pip3
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_iqsec1 import gdp as five, gtp as switched
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArfExchange(Component):
    source = (
        "Borrow ARAP2 1 T unit-input recruitment and 2 T residence, "
        "allow two free GEF uses per T. Assume equal 1 U half-scales "
        "for GDP-loaded clients and 2/T maximum at unit GTP to match "
        "IQSEC1 at one U single substrate. INPP5K shares PIP3."
    )
    free: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    active5: Stock = reads_amount(U)
    active6: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    clients = share(five, capacity=limit * five, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(2 / (U * T), nonnegative=True)
    _rate = turnover * local * donor / (1 * U + five + six)
    recruit = cycle(rate=capture * free * lipid, per_cycle=[move(1, free, local), spend(1, lipid)])
    release = cycle(rate=off * local, per_cycle=[move(1, local, free), form(1, lipid)])
    load5 = cycle(rate=_rate * five, per_cycle=[move(1, five, active5), move(1, donor, displaced)],
                  publish_extent=True)
    load6 = cycle(rate=_rate * six, per_cycle=[move(1, six, active6), move(1, donor, displaced)],
                  publish_extent=True)


free = cell.stock(cytosol, "available_cyth1", U)
local = cell.stock(cytosol, "surface_pip3_cyth1", U)
parts: tuple[Component, ...] = (
    ArfExchange(free=free, lipid=pip3, local=local, five=five, six=mobile,
                active5=switched, active6=active, donor=gtp, displaced=gdp),
    synthesis(free, 0 * U / T, source="Optional recruitable CYTH1 pulse."),
    degradation(free, 0.05 / T, source="Borrow FGD1 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, local: 0 * U}
