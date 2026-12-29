"""For the eligible l02_bos cohort, vary OST-A at fixed BOS and donor.
Count each occupied translocon toward ribosomes and OST-A. Transfer
moves one donor glycan into cargo and releases one dolichyl diphosphate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_bos import targeted
from runs.contributions.l02_ost import donor, carrier
from runs.contributions.translation import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TransloconOST(Component):
    source = (
        "Reactome 99 R-HSA-9987039, PMID 36261522: substrate-dependent "
        "OST recruitment to Sec61-TRAP. Restrict added OST-A to a pulse "
        "with a competent luminal segment and one accessible acceptor. "
        "TRAP assumed prebound. Count one intact STT3A complex per "
        "translocon, excluding concurrent multipass docking. Assume 1 T "
        "capture at unit pools and 1 T mean occupancy without donor. "
        "Pool successful transfer (RHEA:22980) and termination, with "
        "equal competing dissociation at 1 U donor. No folding inference."
    )
    chain: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    allocation = share(occupied, capacity=ceiling * occupied, grant=proportional)
    enzyme_access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    engage = cycle(rate=binding * chain * enzyme,
                   per_cycle=[move(1, chain, occupied), spend(1, enzyme)])
    detach = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, chain), form(1, enzyme)])
    finish = cycle(rate=transfer * occupied * lipid,
                   per_cycle=[move(1, occupied, ribosome), form(1, enzyme),
                              move(1, lipid, spent), form(1, cargo)], publish_extent=True)


active = cell.stock(cytosol, "er_ost_a_available", U)
bound = cell.stock(cytosol, "sec61_trap_ost_a_multipass_ribosomes", U)
modified = cell.stock(cytosol, "er_ost_a_multipass_glycoprotein", U)
routing = TransloconOST(chain=targeted, enzyme=active, occupied=bound, lipid=donor,
                       spent=carrier, cargo=modified, ribosome=free)
supply = synthesis(active, 0 * U / T, source="Optional intact ER complex pulse.")
loss = degradation(active, 0.05 / T, source="Assume 20 T lifetime for free OST-A.")
parts: tuple[Component, ...] = (routing, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U, modified: 0 * U}
