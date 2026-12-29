"""Allocate a subset of nucleolar WDR46 to UTP7 sites on early SSU
assembly sets. Only uncommitted scaffold supports l05_wdr46 retention
in this limiting competition case. Follow WDR75 and NOL11 loading,
U3 capture and downstream A1. No change to Pol I abundance implied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_wdr46 import scaffold
from runs.contributions.l06_utpa_joint import core
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Utp7Supply(Component):
    source = (
        "O15213 PMID 34516797 human SSU processome structures, "
        "PMID 23848194 nucleolar scaffold role. Assume one WDR46 "
        "per functional set with other early factors permissive. "
        "Allocation before UTP-A completion is an accounting order. "
        "Borrow 1/(U T) nucleolar encounter. Retain the committed "
        "protein in the generic recycled SSU set."
    )
    scaffold: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    commit = cycle(rate=encounter * scaffold * partial,
                   per_cycle=[move(1, partial, ready), spend(1, scaffold)], publish_extent=True)


partial = cell.stock(nucleus, "ssu_before_utp7_wdr75_nol11_fbl", U)
parts: tuple[Component, ...] = (
    Utp7Supply(scaffold=scaffold, partial=partial, ready=core),
    Access(pool=scaffold).named("wdr46_access"),
    synthesis(scaffold, 0.1 * U / T, source="Balance existing 1 U free WDR46 at idle."),
    degradation(scaffold, 0.1 / T, source="Borrow WDR75 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {partial: 0 * U}
