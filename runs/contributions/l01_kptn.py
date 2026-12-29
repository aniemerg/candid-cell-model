"""Reconstitute an initial scaffold fraction from loose subunits.
Subtract that fraction from l10_kicstor.kicstor at input. Its ongoing
supply and loss stay there. Compare Rag-GTP and mTORC1 recruitment at
fixed leucine with limiting KPTN. Include assembled and retired complexes
in each subunit total, accounting separately for basal replenishment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_kicstor import kicstor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KicstorAssembly(Component):
    source = (
        "doi:10.1038/s41594-025-01693-4 and PDB 25GF, human KPTN-ITFG2 "
        "heterodimer and C12orf66 bound to SZT2. Count one of each. "
        "Assume SZT2 already paired with C12orf66, permissive anionic "
        "membranes and rapid localization after completion. Choose "
        "1 T encounters at unit inputs and 2 T dimer escape, faster "
        "than the existing 20 T lifetime. No KPTN GAP activity."
    )
    kaptin: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(dimer, capacity=limit * dimer, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    complete = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=capture * kaptin * partner, per_cycle=[move(1, kaptin, dimer), spend(1, partner)])
    split = cycle(rate=release * dimer, per_cycle=[move(1, dimer, kaptin), form(1, partner)])
    localize = cycle(rate=complete * dimer * scaffold,
                     per_cycle=[move(1, dimer, assembled), spend(1, scaffold)], publish_extent=True)


kptn, itfg2, dimer, scaffold = (
    cell.stock(cytosol, name, U) for name in (
        "available_kptn", "available_itfg2", "kptn_itfg2", "szt2_c12orf66",
    )
)
parts: tuple[Component, ...] = (
    KicstorAssembly(kaptin=kptn, partner=itfg2, dimer=dimer, scaffold=scaffold, assembled=kicstor),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (kptn, itfg2, dimer, scaffold)}
