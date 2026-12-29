"""Supply an initiator-specific nuclear pulse outside bulk XPOT input.
Compare intact delivery and KEOPS demand across active methyltransferase
levels. Include lost tRNA, both transport states and arriving initiators
in the RNA total. Bound plus docked each reserve XPOT and Ran.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_xpot as x
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class InitiatorMaturation(Component):
    source = (
        "Reactome 99 R-HSA-6783492 and PMID 16043508 support human "
        "TRMT6:TRMT61A activity. Count active sites of assembled complex. "
        "Borrow preferential loss of unmethylated initiator tRNA as a "
        "limiting scenario from yeast (PMID 9851972). Assume 0.25/T loss "
        "only before marking, 1/T marking at 4 U SAM and unit enzyme. "
        "Equal XPOT binding for both forms, using l05_xpot rates, with "
        "three unit requests/T. Assume A37 remains available for KEOPS."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    lost: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    exits = share(precursor, capacity=ceiling * precursor, grant=proportional)
    sites = share(receptor, capacity=ceiling * receptor, grant=proportional)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    turnover = parameter(0.25 / T, nonnegative=True)
    modify = cycle(rate=activity * enzyme * precursor * donor,
                   per_cycle=[move(1, precursor, marked), move(1, donor, spent)], publish_extent=True)
    retire = flow(source=precursor, target=lost, rate=turnover * precursor)
    _binding = x.reaction.binding * receptor * ran
    unmarked_load = cycle(rate=_binding * precursor,
                          per_cycle=[move(1, precursor, bound), spend(1, receptor), spend(1, ran)])
    marked_load = cycle(rate=_binding * marked,
                        per_cycle=[move(1, marked, bound), spend(1, receptor), spend(1, ran)])
    transit = flow(source=bound, target=docked, rate=x.reaction.transit * bound)
    release = cycle(rate=(x.reaction.basal + x.reaction.hydrolysis * gap) * docked,
                    per_cycle=[move(1, docked, delivered), form(1, receptor),
                               form(1, gdp), form(1, pi)], publish_extent=True)


active, precursor, marked, lost, bound = (
    cell.stock(nucleus, name, U) for name in (
        "active_trmt6_trmt61a", "initiator_trna_a58", "initiator_trna_m1a58",
        "retired_initiator_trna", "xpot_ran_gtp_initiator",
    )
)
docked = cell.stock(cytosol, "xpot_ran_gtp_initiator", U)
route = InitiatorMaturation(enzyme=active, precursor=precursor, marked=marked, lost=lost,
                            donor=sam, spent=sah, receptor=x.receptor, ran=x.ran_gtp,
                            bound=bound, docked=docked, gap=x.gap, gdp=x.ran_gdp,
                            pi=x.phosphate_c, delivered=x.substrate)
supply = synthesis(active, 0.1 * U / T, source="Assume 1 U steady active complex sites.")
loss = degradation(active, 0.1 / T, source="Borrow 10 T TRMT1 lifetime.")


class TetramerAssembly(Component):
    source = (
        "CPX-6269, PMID 26470919, PMC5372732. A pair of TRMT6:TRMT61A "
        "heterodimers binds two tRNAs. Add two catalytic site equivalents "
        "only at tetramer completion. Assume 1 T unit-input pairing and "
        "1/T fractional dimer use at 1 U. Keep this additional nuclear "
        "subunit pulse closed before incorporation. Existing supply and "
        "loss count assembled sites, including their paired TRMT6."
    )
    reader: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    assembly = parameter(0.5 / (U * T), nonnegative=True)
    associate = cycle(rate=binding * reader * catalytic,
                      per_cycle=[move(1, reader, pair), spend(1, catalytic)])
    complete = cycle(rate=assembly * pair * pair,
                     per_cycle=[move(2, pair, sites)], publish_extent=True)


# At fixed TRMT6 and initiator input vary TRMT61A. Each site and
# each unassembled heterodimer retains one copy of each protein.
reader = cell.stock(nucleus, "free_trmt6", U)
catalytic = cell.stock(nucleus, "free_trmt61a", U)
pair = cell.stock(nucleus, "trmt6_trmt61a_dimer", U)
assembly = TetramerAssembly(reader=reader, catalytic=catalytic, pair=pair, sites=active)
parts: tuple[Component, ...] = (route, supply, loss, assembly)
start: dict[Stock, Quantity] = {
    active: 1 * U, precursor: 0 * U, marked: 0 * U, lost: 0 * U, bound: 0 * U, docked: 0 * U,
    reader: 0 * U, catalytic: 0 * U, pair: 0 * U,
}
