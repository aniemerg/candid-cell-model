"""Single-use origin slots couple ORC4, translated CDC6 and loaded MCM.

R03 O43929 rows 51987 (IDA, nucleotide binding) and 51989 (IMP,
origin binding). Human ORC assembly in vitro (PMID 17716973) depends
on ATP binding. Track one bound ATP per represented ORC4. Other bound
nucleotides are implicit in the partner set. Release the same ATP on
disassembly. Rapid exchange with the shared nucleocytosolic ATP pool.

Human double hexamers (doi:10.1038/s41586-024-08263-6) motivate counting
two available MCM hexamers per licensing event. Supply these as an
unloaded cohort, separate from any previously loaded sets in l10_cmg.
Approximating one paired origin by a single slot pools partner recruitment
and CDT1 availability. Each licensed slot is retired from this cohort.
Follow loaded MCM and CMG assembly at equal CDC6 supply while varying
ORC4. An occupied slot can also release ORC without consuming the slot.
No genome length, replication timing or firing efficiency is inferred.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l04_cdc6, l10_cmg
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class OriginRecognition(Component):
    source = (
        "O43929 GO:0003688 and PMID 17716973. Illustrative 1/T association "
        "at unit partners, with slower 0.5/T release. Count one ORC4 and "
        "one preassembled complement throughout binding."
    )
    orc4: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    combine = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    assembly = cycle(
        rate=combine * orc4 * partners * atp,
        per_cycle=[spend(1, orc4), spend(1, partners), spend(1, atp), form(1, assembled)],
    )
    separate = cycle(
        rate=dissociation * assembled,
        per_cycle=[spend(1, assembled), form(1, orc4), form(1, partners), form(1, atp)],
    )
    bind = cycle(
        rate=binding * assembled * vacant,
        per_cycle=[spend(1, assembled), spend(1, vacant), form(1, occupied)],
    )
    unbind = cycle(
        rate=dissociation * occupied,
        per_cycle=[spend(1, occupied), form(1, assembled), form(1, vacant)],
    )


class McmLoading(Component):
    source = (
        "Human double hexamer loading. Assume nuclear import competes with "
        "cytosolic CDC6 loss, retain nuclear CDC6 during the short pulse. "
        "Effective cost one ATP per event in addition to ORC-bound ATP. "
        "Assume 1/T loading at unit inputs, proportional allocation above 3/T."
    )
    product: Stock = reads_amount(U)
    cdc6: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    loading = parameter(1 / (U * U * U * U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(product, capacity=ceiling * product, grant=proportional)
    sites = share(occupied, capacity=ceiling * occupied, grant=proportional)
    enter = flow(source=product, target=cdc6, rate=transit * product)
    load = cycle(
        rate=loading * occupied * cdc6 * free * free * atp,
        per_cycle=[
            spend(1, occupied), spend(2, free), spend(1, atp),
            form(1, assembled), form(1, licensed), form(2, loaded), form(1, adp), form(1, pi),
        ],
        publish_extent=True,
    )


orc4, partners, assembled, vacant, occupied, licensed, cdc6, mcm = (
    cell.stock(nucleus, name, U) for name in (
        "free_orc4", "orc4_complement", "atp_bound_orc", "vacant_origins",
        "orc_occupied_origins", "licensed_origins", "cdc6", "unloaded_mcm2_7",
    )
)
recognition = OriginRecognition(
    orc4=orc4, partners=partners, atp=atp_c, assembled=assembled, vacant=vacant, occupied=occupied,
)
loading = McmLoading(
    product=l04_cdc6.product, cdc6=cdc6, occupied=occupied, assembled=assembled,
    licensed=licensed, free=mcm, loaded=l10_cmg.mcm, atp=atp_c, adp=adp_c, pi=phosphate_c,
)
parts: tuple[Component, ...] = (recognition, loading)
# Closed input cohort. Add ORC4 and previously unloaded MCM in a cycling state.
start: dict[Stock, Quantity] = {
    orc4: 0 * U, partners: 1 * U, assembled: 0 * U, vacant: 1 * U, occupied: 0 * U,
    licensed: 0 * U, cdc6: 0 * U, mcm: 0 * U,
}
