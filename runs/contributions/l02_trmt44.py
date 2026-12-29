"""Q8IYL2 532600-1 (IEA), yeast Trm44 experiments PMID 18025252.

Apply Um44 specificity provisionally to human ordinary serine tRNA.
No obligatory modification or stability advantage assumed. For this
comparison treat l10_psph.free as eligible unmodified tRNA. Each
methylated molecule waits for enzyme release and can then enter the
same charged cohort once. No path back to unmodified substrate.
Assume fast nucleocytosolic SAM exchange as in l04_prmt5.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l10_psph as ser
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SerineMethylation(Component):
    source = (
        "Borrow 0.25/(U² T) transfer from l04_prmt5, assume 1 T "
        "residence after methylation, and match l10_psph charging "
        "including ATP cost. Assume proportional access up to 2 U/T."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    ceiling = parameter(2 * U / T, nonnegative=True)
    allocation = share(substrate, capacity=ceiling, grant=proportional)
    enzyme_access = share(enzyme, capacity=ceiling, grant=proportional)
    transfer = parameter(0.25 / (U * U * T), nonnegative=True)
    departure = parameter(1 / T, nonnegative=True)
    charging = parameter(2 / (U * U * U * T), nonnegative=True)
    methylate = cycle(rate=transfer * enzyme * substrate * donor,
                      per_cycle=[spend(1, enzyme), move(1, substrate, held), move(1, donor, spent)])
    release = cycle(rate=departure * held, per_cycle=[move(1, held, modified), form(1, enzyme)])
    charge = cycle(rate=charging * ligase * amino * modified * atp,
                   per_cycle=[move(1, modified, charged), spend(1, amino), move(1, atp, amp), form(1, ppi)],
                   publish_extent=True)


enzyme = cell.stock(cytosol, "free_trmt44", U)
held = cell.stock(cytosol, "trmt44_bound_um44", U)
modified = cell.stock(cytosol, "free_trna_ser_um44", U)
route = SerineMethylation(enzyme=enzyme, substrate=ser.free, donor=sam, spent=sah,
                          held=held, modified=modified, ligase=ser.sars1, amino=ser.serine,
                          atp=ser.atp_c, amp=ser.amp, ppi=ser.ppi, charged=ser.charged)
supply = synthesis(enzyme, 0 * U / T, source="Optional enzyme pulse without continuing supply.")
loss = degradation(enzyme, 0.1 / T, source="10 T free lifetime as for SARS1.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 0 * U, held: 0 * U, modified: 0 * U}
