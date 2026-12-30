"""Finite riboflavin pulse shared between RFVT2 and cytosolic RFK.

Q9HAB3 rows 691798 and 691803 (IDA). doi:10.1038/s41467-025-59255-7
Fig 1c–e measured RFVT2 apparent Km 0.7 µM in HEK293T cells at pH 7.5.
No detected pH dependence for RFVT2. Assume facilitated transport without
obligate proton or sodium coupling. Map 1 U riboflavin to 1 µM in equal
effective reference volumes only for occupancy. No conversion from Vmax
per mg of experimental protein to arbitrary cell time.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs import expression_sources
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RiboflavinTransport(Component):
    source = (
        "Q9HAB3. Extend zero-trans uptake to symmetric competing faces as "
        "a reversible approximation. Assume 1 U/T maximum per U carrier "
        "as for l06_slc6a14. Allocate up to two free pool turnovers per T."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    maximum = parameter(1 / T, nonnegative=True)
    km = parameter(0.7 * U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(inside, capacity=ceiling * inside, grant=proportional)
    _exchange = maximum * carrier / (km + outside + inside)
    uptake = flow(source=outside, target=inside, rate=_exchange * outside, publish_total=True)
    release = flow(source=inside, target=outside, rate=_exchange * inside, publish_total=True)


class RiboflavinKinase(Component):
    source = (
        "PMID 14580199, human RFK MgADP/FMN structure. Assume buffered Mg "
        "and low substrate availability. Use an effective 1 T conversion "
        "time at 1 U RFK and ATP, comparable to membrane exchange."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    convert = cycle(
        rate=activity * enzyme * substrate * atp,
        per_cycle=[move(1, substrate, product), move(1, atp, adp)],
        publish_extent=True,
    )


outside = cell.stock(cytosol, "riboflavin_outside", U)
inside = cell.stock(cytosol, "riboflavin", U)
fmn = cell.stock(cytosol, "fmn", U)
carrier = cell.stock(cytosol, "surface_rfvt2", U)
rfk = cell.stock(cytosol, "active_rfk", U)
transport = RiboflavinTransport(carrier=carrier, outside=outside, inside=inside)
kinase = RiboflavinKinase(enzyme=rfk, substrate=inside, product=fmn, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    transport, kinase,
    *(p for s in (carrier, rfk) for p in (
        synthesis(s, 0.1 * U / T, source="Assume replacement at 1 U active protein."),
        degradation(s, 0.1 / T, source="Synthetic 10 T lifetime as for SLC6A14."),
    )),
)
# Illustrative external pulse at the assumed half-saturation amount.
start: dict[Stock, Quantity] = {
    outside: 0.7 * U, inside: 0 * U, fmn: 0 * U, carrier: 1 * U, rfk: 1 * U,
}


# RFK (UniProt Q969G6, RHEA:14357) supplies the cytosol pool read by RiboflavinKinase.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_rfk = measured_lifetime("RFK", rfk)
parts = life_rfk.renew(parts)
start.update(life_rfk.start)
expression_birth = expression_sources.replace_supply(
    parts, "RFK", life_rfk.arrival, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
