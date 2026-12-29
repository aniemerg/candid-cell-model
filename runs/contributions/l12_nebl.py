"""O76041, cardiac nebulette. PMID 17987659 identifies TPM1
interaction and PMID 12446728 reports stronger binding of combined
tropomyosin and troponin T to chicken nebulette fragments. Transfer
to a human Z-disk-proximal subset with intact troponin. Assume one
available nebulette contact per regulatory segment, distinct from
the short nonmuscle isoform. No ALPK2 access during retention.

At fixed dimer pulse compare TPM1 marking and calcium-gated units
with varying contact supply. Captured retains one dimer and one
troponin. Upon decoration transfer both to the existing blocked unit
with seven mature actins. Count resident only as used nebulette sites.
No second ATP charge or extra contractile units.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_actc1 import mature, troponin, tropomyosin, route
from runs.contributions.l01_cardiac import blocked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProximalDecoration(Component):
    source = __doc__
    sites: Stock = reads_amount(U)
    tpm: Stock = reads_amount(U)
    tnn: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    unit: Stock = reads_amount(U)
    # Match troponin assembly's 1 T capture at unit inputs and 2 T
    # residence. Hold the normal 1 T installation at 7 U polymer.
    limit = parameter(2 / T, nonnegative=True)
    access = share(captured, capacity=limit * captured, grant=proportional)
    bind = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=bind * sites * tpm * tnn,
                    per_cycle=[move(1, sites, captured), spend(1, tpm), spend(1, tnn)])
    detach = cycle(rate=off * captured,
                   per_cycle=[move(1, captured, sites), form(1, tpm), form(1, tnn)])
    install = cycle(rate=route.assembly * (1 * U) * captured * polymer / 7,
                    per_cycle=[move(1, captured, resident), spend(7, polymer), form(1, unit)],
                    publish_extent=True)


sites = cell.stock(cytosol, "nebulette_z_disk_sites", U)
captured = cell.stock(cytosol, "nebulette_tpm1_troponin", U)
resident = cell.stock(cytosol, "installed_nebulette_sites", U)
parts: tuple[Component, ...] = (
    ProximalDecoration(sites=sites, tpm=tropomyosin, tnn=troponin, captured=captured,
                       polymer=mature, resident=resident, unit=blocked),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sites, captured, resident)}
