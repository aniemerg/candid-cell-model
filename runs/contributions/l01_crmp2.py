"""ROCK2 access to unoccupied DPYSL2 in a neuronal tubulin pulse.

OPM-O75116-Q16555, PMID 10818093 and PMID 16260611 support
Rho kinase phosphorylation at Thr555 and loss of tubulin binding.
doi:10.1038/ncb825 supports dimer capture and enhanced assembly.
Transfer to human ROCK2 as a low-load reporter of RhoA-dependent
activity. Do not infer an endocytosis rate. Assume phosphorylation
of free CRMP2 only and no return from pThr555 during this pulse.

Compare tubulin available to TUBA1B tips at fixed CRMP2 and variable
ROCK2. Each carrier complex holds one dimer and one functional CRMP2
unit. Free plus complexed plus marked CRMP2 is fixed. Each marked
unit accounts for one ATP-derived phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l06_ift74 import polymer, soluble
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_rock2 import kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CRMP2(Component):
    source = (
        "Borrow ROCK2 unit RhoA half-scale, assume one transfer per T "
        "at saturating signal and unit other inputs, negligible kinase "
        "competition in the dilute reporter limit. Borrow IFT74 dimer "
        "capture order and buffered nucleotide supply. Assume 1 T "
        "capture at unit tubulin, equal off and insertion hazards of "
        "0.5/T and 2/T access ceilings. Release carrier on incorporation."
    )
    rock: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    exits = share(loaded, capacity=limit * loaded, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    insertion = parameter(0.5 / T, nonnegative=True)
    inhibit = cycle(rate=activity * rock * rho * free * atp / (1 * U + rho),
                    per_cycle=[move(1, free, blocked), move(1, atp, adp)], publish_extent=True)
    load = cycle(rate=capture * free * dimer, per_cycle=[move(1, free, loaded), spend(1, dimer)])
    unload = cycle(rate=off * loaded, per_cycle=[move(1, loaded, free), form(1, dimer)])
    add = cycle(rate=insertion * loaded, per_cycle=[move(1, loaded, free), form(1, lattice)],
                publish_extent=True)


free, blocked, loaded = (
    cell.stock(cytosol, name, U) for name in ("crmp2_sets", "crmp2_pthr555", "crmp2_tubulin")
)
parts: tuple[Component, ...] = (
    CRMP2(rock=kinase, rho=signal, free=free, blocked=blocked, loaded=loaded,
          dimer=soluble, lattice=polymer, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {free: 0 * U, blocked: 0 * U, loaded: 0 * U}
