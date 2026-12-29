"""PMID 31851326. Lysosomal PQLC2 recruits C9orf72-SMCR8-WDR41
during cationic amino acid scarcity. Q6ZP29. Histidine now
competes with proton-coupled PHT1, lysine feeds KARS1. Keep the existing ARF1
GAP assignment. Digested cargo supplies the lumenal lysine and arginine
(l09_ppt1). Assume a lysosome-bound complex loses access to
Golgi ARF1 until release. Compare COPI return and TM4SF5 loading
at fixed total arginine. Count held in both protein balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_slc25a29 import lys_c
from runs.contributions.l08_pht1 import lumen as his_l, his, acid
from runs.contributions.l09_ppt1 import lysosomal_lysine as lys_l
from runs.contributions.l09_tm4sf5 import arginine, lumen, lysosome
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_arf1 import gap
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Picklock(Component):
    source = (
        "PMID 34344826 electrophysiology supports uncoupled reversible "
        "uniport. Assume zero potential, equal effective volumes and "
        "1 U half saturation on either side. Pool gate kinetics into "
        "1/T turnover as for PHT1. Assume equal apparent affinities, "
        "including histidine protonation in the effective scale. Use "
        "PHT1 acid permission without proton movement. Approximate "
        "arginine-specific trans inhibition (PMID 34344826) by a "
        "shared gate delay on either side at 1 U arginine, preserving "
        "zero net flux at equal activities. Model WDR41 recognition by "
        "availability of substrate-free carrier with 1 T encounter at "
        "unit GAP and 2 T residence. Assume transport pauses while held."
    )
    carrier: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    lum: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    histidine_l: Stock = reads_amount(U)
    histidine_c: Stock = reads_amount(U)
    lysine_l: Stock = reads_amount(U)
    lysine_c: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    gate = parameter(1 * U, within=(0.001, 1000))
    half = parameter(1 * U, within=(0.001, 1000))
    transport = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    _available = carrier / (half + lum + cyt + histidine_l + histidine_c + lysine_l + lysine_c)
    _service = transport * _available * acid / (1 * U + acid) * gate / (gate + lum + cyt)
    export_his = cycle(rate=_service * histidine_l, per_cycle=[move(1, histidine_l, histidine_c)],
                       publish_extent=True)
    entry_his = cycle(rate=_service * histidine_c, per_cycle=[move(1, histidine_c, histidine_l)])
    export_lys = cycle(rate=_service * lysine_l, per_cycle=[move(1, lysine_l, lysine_c)],
                       publish_extent=True)
    entry_lys = cycle(rate=_service * lysine_c, per_cycle=[move(1, lysine_c, lysine_l)])
    export = cycle(rate=_service * lum, per_cycle=[move(1, lum, cyt)], publish_extent=True)
    entry = cycle(rate=_service * cyt, per_cycle=[move(1, cyt, lum)], publish_extent=True)
    recruit = cycle(rate=binding * _available * half * enzyme,
                    per_cycle=[move(1, carrier, held), spend(1, enzyme)])
    release = cycle(rate=off * held, per_cycle=[move(1, held, carrier), form(1, enzyme)])


pqlc2 = cell.stock(lysosome, "available_pqlc2", U)
held = cell.stock(lysosome, "pqlc2_wdr41_smcr8_c9orf72", U)
parts: tuple[Component, ...] = (
    Picklock(carrier=pqlc2, enzyme=gap, held=held, lum=lumen, cyt=arginine,
             histidine_l=his_l, histidine_c=his, lysine_l=lys_l, lysine_c=lys_c, acid=acid),
    Access(pool=his_l).named("lysosomal_histidine_access"),
    Access(pool=pqlc2).named("pqlc2_access"),
    Access(pool=gap).named("wdr41_access"),
    Access(pool=lumen).named("lysosomal_arginine_access"),
    synthesis(pqlc2, 0 * U / T, source="Optional lysosome-localized PQLC2 cohort."),
    degradation(pqlc2, 0.05 / T, source="Borrow free PHT1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {pqlc2: 0 * U, held: 0 * U}
