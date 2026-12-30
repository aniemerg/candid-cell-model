"""Posttranslocational competition for mature ER donor.

Follow l09_erad: cytosol indexes ER boundary stocks including luminal
clients, distinct from soluble cargo. Glc3Man9GlcNAc2-PP-dolichol is
supplied separately since l02_glycan product lacks extension and flipping.
One accessible site per client. Assume stable assembled enzyme cohorts
over a short pulse, no basal input of these clients. Synthetic low-load
rates give timescale 1 T at 1 U each. Ignore site differences to isolate
donor depletion. No conversion to experimental time.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l09_erad import presented
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TransferSite(Component):
    source = (
        "CPX-8738 Description (ECO:0005547), RHEA:22980. Human glycoprotein "
        "pulse labeling, PMID 23530066, supports posttranslocational STT3B "
        "access to skipped terminal sites. Use active OST-B complexes "
        "without inferring unresolved Q13454 multiplicity."
    )
    ost: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    attach = cycle(
        rate=activity * ost * donor * chain,
        per_cycle=[spend(1, donor), spend(1, chain), form(1, modified), form(1, carrier)],
        publish_extent=True,
    )


class DonorAccess(Component):
    source = "Assume proportional sharing at a fixed membrane throughput limit."
    available: Stock = reads_amount(U)
    throughput = parameter(4 * U / T, nonnegative=True)
    allocation = share(available, capacity=throughput, grant=proportional)


class Trimming(Component):
    source = (
        "Human cell line evidence PMID 25092655 supports sequential EDEM "
        "mannose trimming. Pool deglucosylation, EDEM steps and presentation "
        "only for preselected persistently misfolded clients. Track clients "
        "rather than released sugars. No obligatory ERAD of general cargo."
    )
    machinery: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    processing = parameter(1 / (U * T), nonnegative=True)
    present = flow(source=client, target=eligible, rate=processing * machinery * client)


ost = cell.stock(cytosol, "er_ost_b_8738", U)
edem = cell.stock(cytosol, "er_active_trimming_capacity", U)
donor = cell.stock(cytosol, "er_mature_llo", U)
carrier = cell.stock(cytosol, "er_dol_pp", U)
client = cell.stock(cytosol, "er_ost_b_erad_client", U)
modified = cell.stock(cytosol, "er_ost_b_erad_glycoprotein", U)
other = cell.stock(cytosol, "er_ost_b_other_client", U)
cargo = cell.stock(cytosol, "er_ost_b_other_glycoprotein", U)

access = DonorAccess(available=donor)
tag = TransferSite(ost=ost, donor=donor, chain=client, modified=modified,
                   carrier=carrier).named("ost_b_erad")
load = TransferSite(ost=ost, donor=donor, chain=other, modified=cargo,
                    carrier=carrier).named("ost_b_cargo")
trim = Trimming(machinery=edem, client=modified, eligible=presented)
parts: tuple[Component, ...] = (
    access, tag, load, trim,
    # Free OST-B now moves into occupied complexes with competing clients.
    Access(pool=ost).named("er_ost_b_free_access"),
)
start: dict[Stock, Quantity] = {
    ost: 1 * U, edem: 1 * U, donor: 0 * U, carrier: 0 * U,
    client: 0 * U, modified: 0 * U, other: 0 * U, cargo: 0 * U,
}
