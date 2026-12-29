"""R-HSA-3371467. PMID 19229036 reports prolonged human Hsp70
promoter binding with SIRT1. Represent one limiting K80 acetyl
per HSF1 trimer in the target-associated chaperone assembly.
Treat target association as proximity until DNA binding returns.
Fold rapid SIRT1 encounter and release into the nuclear H4 rate.

Transfer an optional HSPA1A locus cohort from accessible to marked
at initialization, including one DNAJB1 dimer and ATP-loaded HSPA8
per trimer as in l02_dnajb1. Compare HSPA1A RNA and NAD products
at matched marked input with varying SIRT1. One acetyl-ADPR and
one NAM per restoration, water buffered. Release the target before
handing the intact assembly to existing ATP-dependent disassembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount
from runs.contributions import l02_dnajb1 as recovery, l03_hsbp1 as hs, l07_sirt1 as sirt
from runs.nuclear_inventory import cell, nucleus


class TargetRelease(Component):
    source = "Assume 1 T active residence matching DNAJB1 reset and full HSF1 site output."
    restored: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    locus: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    off = parameter(1 / T, nonnegative=True)
    induce = flow(source=external("implicit_nucleotides"), target=message,
                  rate=hs.parts[0].output * restored, publish_total=True)
    leave = cycle(rate=off * restored, per_cycle=[move(1, restored, engaged), form(1, locus)])


marked = cell.stock(nucleus, "hspa1a_dnajb1_hspa8_hsf1_k80ac", U)
restored = cell.stock(nucleus, "hspa1a_dnajb1_hspa8_hsf1", U)
parts: tuple[Component, ...] = (
    sirt.H4K16Turnover(enzyme=sirt.sirt1, modified=marked, available=restored, cofactor=sirt.nad,
                       released=sirt.nicotinamide, acetyl_product=sirt.acetyl_adpr).named("hsf1_k80_erase"),
    TargetRelease(restored=restored, engaged=recovery.engaged, locus=hs.locus, message=hs.message),
)
start: dict[Stock, Quantity] = {marked: 0 * U, restored: 0 * U}
