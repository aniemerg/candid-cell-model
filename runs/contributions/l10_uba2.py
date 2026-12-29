"""Recycle mature SUMO1 into shared charged UBC9 through nuclear E1.

Compare PCNA or RXRalpha tagging after the initial donor pulse with
and without E1 transfer. Count one SUMO per loaded E1 and charged UBC9
in addition to free and client-bound forms. Each discharge returns E1,
and each ATP spent yields AMP plus PPi even if free E2 is limiting.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l10_exchange import atp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SumoCharging(Component):
    source = (
        "Reactome R-HSA-2990833 and R-HSA-2993780. PMID 15660128 "
        "human SAE1/UBA2 structures and E2 recruitment support consecutive "
        "thioesters. Lump adenylation and first transfer with buffered Mg, "
        "using the nucleocytosolic ATP pool. Omit double loading. Borrow "
        "l09_arf unit-input transfer of 1 U/T for each step. Assume "
        "free E1 access up to twice this per unit enzyme before allocation."
    )
    e1: Stock = reads_amount(U)
    thioester: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    ubc9: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(e1, capacity=limit * e1, grant=proportional)
    activate = cycle(rate=activation * e1 * sumo * atp,
                     per_cycle=[move(1, e1, thioester), spend(1, sumo),
                                move(1, atp, amp), form(1, ppi)],
                     publish_extent=True)
    charge = cycle(rate=transfer * thioester * ubc9,
                   per_cycle=[move(1, thioester, e1), move(1, ubc9, loaded)],
                   publish_extent=True)


e1 = cell.stock(nucleus, "active_sae1_uba2", U)
loaded = cell.stock(nucleus, "sae1_uba2_sumo1_thioester", U)
charging = SumoCharging(e1=e1, thioester=loaded, sumo=released, ubc9=free,
                         loaded=charged, atp=atp_c, amp=amp, ppi=ppi)
parts: tuple[Component, ...] = (
    charging,
    synthesis(e1, 0.05 * U / T, source="Assume assembled E1 supply balances loss at 0.5 U free."),
    degradation(e1, 0.1 / T, source="Assume 10 T free lifetime and protection while loaded."),
)
# Match initial UBC9 amount. No extra SUMO1 introduced.
start: dict[Stock, Quantity] = {e1: 0.5 * U, loaded: 0 * U}
