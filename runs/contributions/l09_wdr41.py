"""PMID 31851326. Lysosomal PQLC2 recruits C9orf72-SMCR8-WDR41
during cationic amino acid scarcity. Use arginine as the changing
substrate with other competitors held low. Keep the existing ARF1
GAP assignment. Assume a lysosome-bound complex loses access to
Golgi ARF1 until release. Compare COPI return and TM4SF5 loading
at fixed total arginine. Count held in both protein balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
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
        "1/T turnover as for PHT1. Approximate WDR41 recognition by "
        "availability of substrate-free carrier with 1 T encounter at "
        "unit GAP and 2 T residence. Assume transport pauses while held."
    )
    carrier: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    lum: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    transport = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    _available = carrier / (half + lum + cyt)
    export = cycle(rate=transport * _available * lum, per_cycle=[move(1, lum, cyt)], publish_extent=True)
    entry = cycle(rate=transport * _available * cyt, per_cycle=[move(1, cyt, lum)], publish_extent=True)
    recruit = cycle(rate=binding * _available * half * enzyme,
                    per_cycle=[move(1, carrier, held), spend(1, enzyme)])
    release = cycle(rate=off * held, per_cycle=[move(1, held, carrier), form(1, enzyme)])


pqlc2 = cell.stock(lysosome, "available_pqlc2", U)
held = cell.stock(lysosome, "pqlc2_wdr41_smcr8_c9orf72", U)
parts: tuple[Component, ...] = (
    Picklock(carrier=pqlc2, enzyme=gap, held=held, lum=lumen, cyt=arginine),
    Access(pool=pqlc2).named("pqlc2_access"),
    Access(pool=gap).named("wdr41_access"),
    Access(pool=lumen).named("lysosomal_arginine_access"),
    synthesis(pqlc2, 0 * U / T, source="Optional lysosome-localized PQLC2 cohort."),
    degradation(pqlc2, 0.05 / T, source="Borrow free PHT1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {pqlc2: 0 * U, held: 0 * U}
