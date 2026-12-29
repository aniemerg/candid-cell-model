"""R-HSA-8955245. Select DCAF13 and nuclear CUL4A-RBX1.
Structure 2026 S0969212626000560 supports exchange of DDB1-DCAF
units. Resolve the joint Reactome product before departure of the
adaptor module. Compare SSU recruitment, DCUN1D4 activation and
CAND1 access for CUL1. Count joint in all five subunit totals.
No attack on active neddylated ligases. Hepatocyte CAND1 lifetime
(PMID 29449567 row 652) cannot set the exchange time in T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_cand1 import factor
from runs.contributions.l09_crbn import ddb1
from runs.contributions.l09_dcaf13 import factor as dcaf
from runs.contributions.l09_dcun1d4 import precursor_a
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus


class ExchangeContact(InhibitorBinding):
    source = (
        "Borrow CAND1-CUL1 association 1/(U T) and dissociation "
        "0.5/T for each binary contact. Assume equal access of "
        "unoccupied DDB1 and free DCAF13."
    )


class CulFourSwap(Component):
    source = (
        "Model transient joint occupancy with tenfold faster "
        "module release than basal and reciprocal reassociation "
        "at 1/(U T). Lower CAND1 affinity for occupied scaffold "
        "by the same factor to close the equilibrium cycle."
    )
    ligase: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(5 / T, nonnegative=True)
    engage = cycle(rate=on * ligase * factor,
                   per_cycle=[move(1, ligase, joint), spend(1, factor)])
    release = cycle(rate=off * joint, per_cycle=[move(1, joint, ligase), form(1, factor)])
    eject = cycle(rate=off * joint, per_cycle=[move(1, joint, protected), form(1, module)],
                  publish_extent=True)
    reload = cycle(rate=on * protected * module,
                   per_cycle=[move(1, protected, joint), spend(1, module)])


class CommdCompetition(Component):
    source = (
        "R-HSA-8955285. PMID 21778237 supports COMMD1 antagonism "
        "of CAND1. Assume a nuclear COMMD1-containing CCDC22 unit "
        "distinct from cytosolic Commander. Model reversible exchange "
        "on intact DCAF13 assemblies at 1/(U T) in both directions "
        "and support release at 0.5/T as in ExchangeContact."
    )
    support: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    swap = cycle(rate=on * occupied * support,
                 per_cycle=[move(1, occupied, displaced), spend(1, support), form(1, free)],
                 publish_extent=True)
    reverse = cycle(rate=on * displaced * free,
                    per_cycle=[move(1, displaced, occupied), spend(1, free), form(1, support)])
    release = cycle(rate=off * displaced,
                    per_cycle=[move(1, displaced, ligase), form(1, support)])
    associate = cycle(rate=on * ligase * support / 10,
                      per_cycle=[move(1, ligase, displaced), spend(1, support)])


# Equal equilibrium ratios with joint occupancy (1/5 U inverse).
# The displaced state holds the DDB1-DCAF13 module and CUL4A-RBX1
# with COMMDs:CCDC22. Released CAND1 can engage CUL1 immediately.
support = cell.stock(nucleus, "nuclear_commd_ccdc22", U)
displaced = cell.stock(nucleus, "commd_ccdc22_crl4a_dcaf13", U)
module, inactive, held, joint = states = tuple(cell.stock(nucleus, name, U) for name in (
    "available_ddb1_dcaf13", "unneddylated_crl4a_dcaf13", "cand1_cul4a_rbx1", "cand1_crl4a_dcaf13",
))
parts: tuple[Component, ...] = (
    CommdCompetition(support=support, occupied=joint, displaced=displaced, free=factor, ligase=inactive),
    Access(pool=support).named("nuclear_commd_access"),
    Access(pool=displaced).named("nuclear_commd_crl4a_access"),
    ExchangeContact(inhibitor=dcaf, partner=ddb1, bound=module).named("pair_ddb1_dcaf13"),
    ExchangeContact(inhibitor=module, partner=precursor_a, bound=inactive).named("dock_ddb1_dcaf13"),
    ExchangeContact(inhibitor=factor, partner=precursor_a, bound=held).named("dock_cand1_cul4a"),
    CulFourSwap(ligase=inactive, factor=factor, joint=joint, protected=held, module=module),
    *(Access(pool=s).named("cand1_cul4a_" + label + "_access") for s, label in zip(
        states, ("module", "inactive", "held", "joint"),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, support, displaced)}
