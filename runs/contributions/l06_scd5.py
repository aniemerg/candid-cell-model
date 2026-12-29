"""Follow an ER stearoyl-CoA pulse into the existing LPC cohort.

Compare SCD5 activity at fixed PNPLA6 expression and follow LPC hydrolysis.
Count stearoyl, oleoyl and new PC for the C18 chain balance. Each PC
returns one CoA to the cytosolic pool. No fatty-acid mass inferred.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l01_naa80 import coa
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_pnpla6 import lpc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ERDesaturation(Component):
    source = (
        "Q86SK9 RHEA:19721, PMID 15610069 and 15907797. Track only the "
        "18:0 route. Count one NADH per two one-electron cytochrome b5 "
        "reductions, assuming rapid paired transfer, sufficient reductase "
        "and buffered O2, water and protons. No double debit for electrons. "
        "PMC2268545 mouse LPCAT4 substrate assays motivate oleoyl transfer "
        "to LPC as a hypothesis for human MBOAT2. Only compatible 1-acyl "
        "LPC considered. Proportionally share it with PNPLA6."
    )
    desaturase: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    stearoyl: Stock = reads_amount(U)
    oleoyl: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(acceptor, capacity=ceiling * acceptor, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    desaturate = cycle(
        rate=activity * desaturase * stearoyl * reduced,
        per_cycle=[move(1, stearoyl, oleoyl), move(1, reduced, oxidized)], publish_extent=True,
    )
    acylate = cycle(
        rate=transfer * transferase * oleoyl * acceptor,
        per_cycle=[spend(1, oleoyl), move(1, acceptor, pc), form(1, released)], publish_extent=True,
    )


scd5 = cell.stock(cytosol, "er_active_scd5", U)
mboat2 = cell.stock(cytosol, "er_active_mboat2", U)
stearoyl = cell.stock(cytosol, "stearoyl_coa", U)
oleoyl = cell.stock(cytosol, "oleoyl_coa", U)
pc = cell.stock(cytosol, "er_oleoyl_pc", U)
reaction = ERDesaturation(desaturase=scd5, transferase=mboat2, stearoyl=stearoyl,
                          oleoyl=oleoyl, reduced=nadh, oxidized=nad, acceptor=lpc, pc=pc, released=coa)
# Synthetic unit-input rates matched to PNPLA6 and slow membrane loss.
# The oleoyl-CoA declared here is spent by SOAT1, by SOAT2 in
# l08b_soat2, by LPCAT2 and by the other transfer routes. It had no
# allocation policy either; its one policy belongs here.
parts: tuple[Component, ...] = (reaction, Access(pool=oleoyl).named(
    "cytosolic_oleoyl_coa_access"), *(
    part for protein in (scd5, mboat2) for part in (
        synthesis(protein, 0.02 * U / T, source="Effective production and ER insertion."),
        degradation(protein, 0.02 / T, source="Borrow assumed PNPLA6 retirement rate."),
    )
))
start: dict[Stock, Quantity] = {
    scd5: 1 * U, mboat2: 1 * U, stearoyl: 0 * U, oleoyl: 0 * U, pc: 0 * U,
}
