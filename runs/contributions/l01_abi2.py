"""Compare cap-dependent CYFIP1 release with direct ABI2 assembly
at equal WASF1 and BRK1. Supply free CYFIP1 separately from FMRP-bound
protein. Count one ABI2 per trimer and direct completion, one NCKAP1
per dimer and completion. Follow Rac3 and Arp2/3 use after WRC pooling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_brk1 import chain, wave, nap
from runs.contributions.l12_rac3 import wrc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AbiTwoAssembly(Component):
    source = (
        "Q9NYB9 and PMID 21107423, WAVE1-ABI2-BRK1 trimer with "
        "NCKAP1-CYFIP1 dimer. Borrow l01_brk1 1 T encounters at unit "
        "partners and assume stable subassemblies during this pulse. "
        "Use equal downstream activity after assembly. Allow trimer "
        "reformation plus two competing ABI choices at 5/T."
    )
    brick: Stock = reads_amount(U)
    wave: Stock = reads_amount(U)
    abi: Stock = reads_amount(U)
    nap: Stock = reads_amount(U)
    cyfip: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    chain_limit = parameter(5 / T, nonnegative=True)
    bricks = share(brick, capacity=chain_limit * brick, grant=proportional)
    waves = share(wave, capacity=ceiling * wave, grant=proportional)
    partners = share(nap, capacity=ceiling * nap, grant=proportional)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    joining = parameter(1 / (U * T), nonnegative=True)
    build = cycle(rate=assembly * abi * brick * wave,
                  per_cycle=[move(1, abi, trimer), spend(1, brick), spend(1, wave)])
    pair = cycle(rate=pairing * nap * cyfip,
                 per_cycle=[spend(1, nap), spend(1, cyfip), form(1, dimer)])
    finish = cycle(rate=joining * trimer * dimer,
                   per_cycle=[move(1, trimer, complete), spend(1, dimer)], publish_extent=True)


abi, cyfip, trimer, dimer = (
    cell.stock(cytosol, name, U) for name in (
        "wave_available_abi2", "wave_available_cyfip1", "wasf1_abi2_brk1", "nckap1_cyfip1",
    )
)
parts: tuple[Component, ...] = (
    AbiTwoAssembly(brick=chain, wave=wave, abi=abi, nap=nap, cyfip=cyfip,
                   trimer=trimer, dimer=dimer, complete=wrc),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (abi, cyfip, trimer, dimer)}
