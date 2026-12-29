"""Transfer extracellular vesicle PE to the HDL pool sensed by ILDR1.

Only HDL engaged in transfer is temporarily unavailable for signaling.
Offered + engaged HDL is conserved. Donor PE + loaded PLTP + engaged
HDL + delivered tracer counts lipid separately from particle number.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l08_ildr1 import hdl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeTransfer(Component):
    source = (
        "P55058 rows 310638 and 310664 IDA. PMID 8908155 measured "
        "fluorescent phospholipid transfer from vesicles to HDL3 by "
        "human plasma PLTP. Assume dilute PE tracer, no saturation of "
        "HDL acceptance, one occupied PLTP equivalent per tracer and a "
        "short ternary encounter. Temporary exclusion from ILDR1 is "
        "hypothetical. Match 1 T unit-input capture to ILDR1 recruitment "
        "and assume faster 0.25 T release. No exchange with ER PE."
    )
    donor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    release = parameter(4 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    extract = cycle(
        rate=binding * donor * free,
        per_cycle=[spend(1, donor), move(1, free, loaded)],
    )
    dock = cycle(
        rate=docking * loaded * particle,
        per_cycle=[spend(1, loaded), move(1, particle, engaged)],
    )
    unload = cycle(
        rate=release * engaged,
        per_cycle=[move(1, engaged, particle), form(1, free), form(1, delivered)],
        publish_extent=True,
    )


donor = cell.stock(cytosol, "external_vesicle_pe", U)
free = cell.stock(cytosol, "secreted_pltp", U)
loaded = cell.stock(cytosol, "loaded_pltp_pe", U)
engaged = cell.stock(cytosol, "pltp_pe_hdl", U)
delivered = cell.stock(cytosol, "hdl_pe_tracer", U)
transport = PeTransfer(
    donor=donor, free=free, loaded=loaded, particle=hdl, engaged=engaged, delivered=delivered,
)
supply = synthesis(free, 0 * U / T, source="Optional external PLTP supply, secretion implicit.")
loss = degradation(free, 0.05 / T, source="Assume 20 T free lifetime and protection during transfer.")
parts: tuple[Component, ...] = (transport, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (donor, free, loaded, engaged, delivered)}
