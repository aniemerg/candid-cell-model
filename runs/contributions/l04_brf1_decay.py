"""Resolve the decapping branch for a supplied ZFP36L1-bound host RNA.

R-HSA-450488 and PMID 15687258 implicate DCP1A, DCP2 and XRN1.
BRF1 here is cytosolic ZFP36L1, unrelated to the Pol III initiation
factor. Assume one exchangeable DCP1A per bound RNA. Release intact
adaptors upon cap hydrolysis. Share DCP2 activity and the methyl-GDP
pool with l04_dcp2. Retain distinct body counts in the common XRN1
competition. Other decay directions are outside this cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_dcp2 as decay, l04_pnrc2 as bridge
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AREDecay(Component):
    source = "R-HSA-450488. Assume 1 T recruitment at unit DCP1A, like PNRC2."
    bound: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(adaptor, capacity=ceiling * adaptor, grant=proportional)
    recruit = cycle(
        rate=binding * bound * adaptor,
        per_cycle=[spend(1, bound), spend(1, adaptor), form(1, complexed)],
    )
    hydrolyze = cycle(
        rate=decay.decapping.activity * enzyme * complexed,
        per_cycle=[spend(1, complexed), form(1, adaptor), form(1, factor),
                   form(1, body), form(1, cap)], publish_extent=True,
    )


bound = cell.stock(cytosol, "zfp36l1_are_message", U)
free = cell.stock(cytosol, "available_zfp36l1", U)
docked = cell.stock(cytosol, "dcp1a_zfp36l1_message", U)
handoff = AREDecay(
    bound=bound, factor=free, adaptor=bridge.dcp1a, complexed=docked,
    enzyme=decay.dcp2, body=decay.are_body, cap=decay.cap,
)
parts: tuple[Component, ...] = (handoff,)
# Optional bound cohort. Free supply matches the DCP1A pulse.
start: dict[Stock, Quantity] = {bound: 0 * U, free: 0.5 * U, docked: 0 * U}
