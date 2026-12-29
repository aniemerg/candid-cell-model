"""CENP-M occupancy can add a CENP-T recruitment site to renewed positions.

Q9NSP4 GO:0000939 IPI 712714 places CENP-M in the inner kinetochore.
Human HIKM reconstitution and cell data (Basilico et al., PMC4080450)
motivate requiring CENP-M for stable HIKM and CENP-T/W recruitment.
Human reconstitution (PMID 28012276) gives one MIS12:NDC80 module each
for CENP-C and phosphorylated CENP-T. The two extra direct NDC80 contacts
are excluded from the MIS12 count. Assume a competent CENP-C on every
renewed position as in l07_mis18 and resolve mitotic phosphorylation in l07_cenpt.

Supply up to 1 U CENP-M during renewal, then switch the existing mitotic
parameter on in the next interval. Each occupied position spends one
partner set (H/I/K plus T/W). It exits renewal only once. Its presentation
counts one CENP-C dock and releases a CENP-T scaffold for marking.
The unoccupied route still supplies one. No change in chromosome number.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l07_mis18 as renewal
from runs.contributions.l01_knl import sites
from runs.nuclear_inventory import cell, nucleus


class InnerAssembly(Component):
    source = "Assume stable capture in 1 T at unit inputs as for Mis18 delivery."
    position: Stock = reads_amount(U)
    cenpm: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    docks: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(position, capacity=ceiling * position, grant=proportional)
    capture = cycle(
        rate=association * cenpm * partners * position * (1 - renewal.renewal.mitotic),
        per_cycle=[spend(1, position), spend(1, cenpm), spend(1, partners), form(1, occupied)],
    )
    present = cycle(
        rate=renewal.renewal.exposure * renewal.renewal.mitotic * occupied,
        per_cycle=[spend(1, occupied), form(1, exposed), form(1, docks)],
        publish_extent=True,
    )


cenpm = cell.stock(nucleus, "free_cenpm", U)
partners = cell.stock(nucleus, "cenp_hik_tw_sets", U)
occupied = cell.stock(nucleus, "cenpm_occupied_positions", U)
exposed = cell.stock(nucleus, "cenpm_exposed_cenpt", U)
presented = cell.stock(nucleus, "cenpm_presented_scaffolds", U)
start: dict[Stock, Quantity] = {
    cenpm: 0 * U, partners: 1 * U, occupied: 0 * U, presented: 0 * U, exposed: 0 * U,
}
assembly = InnerAssembly(
    position=renewal.deposited, cenpm=cenpm, partners=partners,
    occupied=occupied, exposed=exposed, docks=sites,
)
parts: tuple[Component, ...] = (assembly,)
