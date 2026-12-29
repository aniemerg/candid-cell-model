"""Compare palmitate uptake at fixed CD36 precursor and bath pulses.

Track FABP1 loading and ACSL1 trapping. Sum CD36 over all three
states. Each sorted or delivered receptor holds one new palmitate
in addition to the mobile, bound and esterified fatty acid pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l08_fabp1 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CD36Delivery(Component):
    source = (
        "Q9NPG8 RHEA:36683. DOI 10.1016/j.celrep.2018.12.022 supports "
        "Golgi DHHC4 sorting of CD36 and surface DHHC5 maintenance in "
        "adipocytes. Track one remaining sorting site in an optional "
        "human pulse, assuming maintenance sufficient over transit. "
        "PMID 20637247 suggests residual trafficking, omitted for this "
        "dependent fraction. Assume 1/T sorting at unit donor and enzyme, "
        "2 T transit. Approximate CD36 facilitation by extra symmetric "
        "exchange matching FABP1 basal passage at unit receptor, without "
        "specifying a pore. Share bath above two pool equivalents/T."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    sorted_cd36: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    supply = share(outside, capacity=limit * outside, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    passage = parameter(0.5 / (U * T), nonnegative=True)
    attach = cycle(rate=transfer * enzyme * precursor * donor,
                   per_cycle=[move(1, precursor, sorted_cd36), move(1, donor, coa)], publish_extent=True)
    delivery = flow(source=sorted_cd36, target=surface, rate=transit * sorted_cd36)
    inward = flow(source=outside, target=inside, rate=passage * surface * outside, publish_total=True)
    outward = flow(source=inside, target=outside, rate=passage * surface * inside, publish_total=True)


enzyme, precursor, sorted_cd36, surface = (
    cell.stock(cytosol, label, U) for label in
    ("golgi_active_zdhhc4", "golgi_cd36_precursor", "sorted_cd36", "surface_cd36")
)
parts: tuple[Component, ...] = (
    CD36Delivery(enzyme=enzyme, precursor=precursor, sorted_cd36=sorted_cd36,
                 surface=surface, donor=acyl_c, coa=coa, outside=bath, inside=palmitate),
    synthesis(enzyme, 0.1 * U / T, source="Assume unit steady Golgi enzyme."),
    degradation(enzyme, 0.1 / T, source="Borrow ZDHHC15 illustrative 10 T lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, precursor: 0 * U, sorted_cd36: 0 * U, surface: 0 * U}
