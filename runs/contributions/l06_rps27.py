"""A zinc-dependent RPS27 cohort joins the DIMT1 processing route.

NCBI Gene 6232, human C4 zinc-binding domain. P42677, PMID 23636399
human 40S constituent. Assume a pre-40S cohort lacking eS27 receives
one zinc-loaded protein before DIMT1 capture. This ordering and nuclear
metalation are modeling choices. No claim that DIMT1 senses zinc.
Each particle entering the shared pathway retains one zinc and eS27
through maturation. Count cumulative incorporation in their balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_dimt1 import precursor
from runs.contributions.l09_zip11 import exchangeable
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Es27Assembly(Component):
    source = (
        "Borrow UTP20 1/T capture at 0.25 U partner and ZIP11 0.5/T "
        "scale for reversible release. Compete with ZIP11 for nuclear "
        "metal using 2/T access. No measured dissociation constant."
    )
    apo: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    metals = share(zinc, capacity=limit * zinc, grant=proportional)
    proteins = share(apo, capacity=limit * apo, grant=proportional)
    fates = share(loaded, capacity=limit * loaded, grant=proportional)
    binding = parameter(4 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=binding * apo * zinc,
                 per_cycle=[move(1, apo, loaded), spend(1, zinc)])
    unload = cycle(rate=off * loaded,
                   per_cycle=[move(1, loaded, apo), form(1, zinc)])
    assemble = cycle(rate=binding * loaded * waiting,
                     per_cycle=[move(1, waiting, ready), spend(1, loaded)],
                     publish_extent=True)


apo = cell.stock(nucleus, "apo_rps27", U)
loaded = cell.stock(nucleus, "zinc_rps27", U)
waiting = cell.stock(nucleus, "pre40s_lacking_rps27", U)
parts: tuple[Component, ...] = (
    Es27Assembly(apo=apo, zinc=exchangeable, loaded=loaded, waiting=waiting, ready=precursor),
    synthesis(apo, 0.0125 * U / T, source="Borrow RPS12 nuclear delivery."),
    degradation(apo, 0.05 / T, source="Borrow RPS12 free loss. Metalated forms protected."),
)
# Optional pre-40S and nuclear zinc inputs. No new precursor supply.
start: dict[Stock, Quantity] = {apo: 0.25 * U, loaded: 0 * U, waiting: 0 * U}
