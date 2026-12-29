"""One C20 omega-6 chain travels from DGLA-CoA to arachidonoyl PC.

Compare LPCAT3 transfer with oleoyl PC formation and PNPLA6 hydrolysis
at matched LPC supply. Count one C20 equivalent per new PC and one
released CoA. Use l06_scd5 for allocation of shared LPC. LPCAT2 and
LPCAT3 draw from the same arachidonoyl-CoA and fill the same PC pool.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l01_naa80 import coa
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l12_pnpla6 import lpc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ArachidonoylRemodeling(Component):
    source = (
        "O60427 rows 55570-73, UniProt O60427 PMID 10601301. Select "
        "20:3n-6 CoA to 20:4n-6 CoA via delta-5 activity. Pool cytochrome "
        "b5 reduction into one cytosolic NADH per desaturation with O2 "
        "and water buffered. doi:10.1038/s41467-021-27244-1 LPCAT3 "
        "structure supports arachidonoyl-CoA and LPC as paired substrates. "
        "Use matched 1/(U² T) rates from l06_scd5 to isolate competition "
        "without fitting substrate preferences."
    )
    desaturase: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    # Borrow the illustrative 2/T access limit used for LPC in l06_scd5.
    acyl_limit = parameter(2 / T, nonnegative=True)
    acyl_access = share(acyl, capacity=acyl_limit * acyl, grant=proportional)
    desaturate = cycle(rate=activity * desaturase * precursor * donor,
                       per_cycle=[move(1, precursor, acyl), move(1, donor, spent)])
    acylate = cycle(rate=transfer * transferase * acyl * acceptor,
                    per_cycle=[spend(1, acyl), move(1, acceptor, product), form(1, released)],
                    publish_extent=True)


fads1 = cell.stock(cytosol, "er_active_fads1", U)
lpcat3 = cell.stock(cytosol, "er_active_lpcat3", U)
dgla = cell.stock(cytosol, "dgla_coa", U)
acyl = cell.stock(cytosol, "arachidonoyl_coa", U)
pc = cell.stock(cytosol, "er_arachidonoyl_pc", U)
path = ArachidonoylRemodeling(desaturase=fads1, transferase=lpcat3, precursor=dgla,
                              acyl=acyl, donor=nadh, spent=nad, acceptor=lpc, product=pc, released=coa)
parts: tuple[Component, ...] = (
    path,
    *(rule for catalyst in (fads1, lpcat3) for rule in (
        synthesis(catalyst, 0.05 * U / T, source="Assume active supply balancing 1 U."),
        degradation(catalyst, 0.05 / T, source="Assume slow retirement over 20 T."),
    )),
)
start: dict[Stock, Quantity] = {fads1: 1 * U, lpcat3: 1 * U, dgla: 0 * U, acyl: 0 * U, pc: 0 * U}
