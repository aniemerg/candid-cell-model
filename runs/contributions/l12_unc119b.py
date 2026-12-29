"""Reactome 99 R-HSA-5638006, PMID 22085962. Myristoylated
NPHP3 release consumes the same active ARL3 cohort as PDE6D cargo.
Resolve the UNC119B branch only. The existing PDE6D reset includes
its own effective GAP activity. Represent ciliary boundary encounters
on the ciliary side and allow rapid Pi exchange with cytosol.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_pde6d import switch
from runs.contributions.l08_dynein2 import cilium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CargoRelease(Component):
    source = (
        "Assume 1/T hazards at unit inputs as for PDE6D, sharing ARL3-GTP "
        "at two pool equivalents per T. Lump entry with capture and membrane "
        "insertion with displacement. RP2 reset in l12_rp2. "
    )
    substrate: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=limit * active, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    enter = cycle(rate=capture * substrate * carrier,
                  per_cycle=[spend(1, substrate), move(1, carrier, loaded)])
    deliver = cycle(rate=release * loaded * active,
                    per_cycle=[move(1, loaded, membrane), move(1, active, busy)], publish_extent=True)


cargo = cell.stock(cytosol, "myristoylated_nphp3", U)
carrier = cell.stock(cytosol, "unc119b", U)
loaded = cell.stock(cilium, "unc119b_nphp3", U)
membrane = cell.stock(cilium, "membrane_nphp3", U)
busy = cell.stock(cilium, "arl3_gtp_unc119b", U)
rp2 = cell.stock(cilium, "available_rp2", U)
delivery = CargoRelease(substrate=cargo, carrier=carrier, loaded=loaded, membrane=membrane,
                        active=switch, busy=busy)
parts: tuple[Component, ...] = (
    delivery,
    synthesis(rp2, 0.05 * U / T, source="Assume boundary delivery balances one active U."),
    degradation(rp2, 0.05 / T, source="Assume 20 T residence before retirement."),
)
# In an NPHP3 pulse add carrier and cargo. Count busy with both ARL3 and carrier.
start: dict[Stock, Quantity] = {
    cargo: 0 * U, carrier: 0 * U, loaded: 0 * U, membrane: 0 * U, busy: 0 * U, rp2: 1 * U,
}
