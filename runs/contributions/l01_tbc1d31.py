"""Compare distal appendage assembly and proteasome use at equal OFD1
and variable TBC1D31 during a cAMP pulse. Count free OFD1, incorporated
appendages, marked, tagged, busy and peptide equivalents together.
Only the centriolar input is accessible. Satellite OFD1 stays separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_pkig import active
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Process, free
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_c2cd3 import ofd1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CentrosomalLicensing(Component):
    source = (
        "Q96DN5, PMID 33934390, centrosomal TBC1D31-praja2 assembly "
        "and PKA-dependent OFD1 Ser735 turnover. Assume 1:1 docking "
        "at unit encounter rate and 2 T residence. Pool transient PKA "
        "alpha and OFD1 contacts into a 1 T transfer at unit partners. "
        "Only marked substrate enters this UPS branch. Borrow SPOP "
        "donor-package stoichiometry, retain phosphate through disposal."
    )
    adaptor: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ligase, capacity=limit * ligase, grant=proportional)
    allocation = share(client, capacity=limit * client, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    dock = cycle(rate=capture * adaptor * ligase, per_cycle=[move(1, ligase, complexed), spend(1, adaptor)])
    detach = cycle(rate=release * complexed, per_cycle=[move(1, complexed, ligase), form(1, adaptor)])
    prime = cycle(rate=activity * complexed * kinase * client * atp,
                  per_cycle=[move(1, client, marked), move(1, atp, adp)], publish_extent=True)


adaptor, ligase, complexed, marked, tagged, busy, products = cohort = tuple(
    cell.stock(cytosol, name, U) for name in (
        "centrosomal_tbc1d31", "free_pja2", "tbc1d31_pja2", "ofd1_ps735",
        "tagged_ofd1", "proteasome_ofd1", "ofd1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    CentrosomalLicensing(adaptor=adaptor, ligase=ligase, complexed=complexed, kinase=active,
                         client=ofd1, marked=marked, atp=atp_c, adp=adp_c),
    Tagging(ligase=complexed, donor=donor, client=marked, tagged=tagged).named("tag_ofd1"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_ofd1"),
    Process(bound=busy, free=free, products=products).named("process_ofd1"),
    synthesis(ligase, 0 * U / T, source="Optional active praja2 supply."),
    degradation(ligase, 0.1 / T, source="Assume 10 T free lifetime, protected while scaffolded."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in cohort}
