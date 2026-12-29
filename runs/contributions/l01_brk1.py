"""Vary free Brick1 trimers with equal WASF1 message and accessory
partners. Compare Rac1-driven release of the CYFIP1 cap block and
Rac3-dependent Arp2/3 recruitment. Count three chains in a free
trimer and one per intermediate, partner set and completed WRC.
Replace preloaded partner sets for this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l06_cyfip1 import partners
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BrickAssembly(Component):
    source = (
        "PMID 18560548, HeLa free BRK1 trimers incorporated preferentially "
        "with newly synthesized partners. Transfer to WAVE1. PMID 21107423 "
        "supports one BRK1 per WRC. Assume productive capture of one "
        "chain with nascent WASF1 and ABI1, remaining two chains available "
        "for further capture. Pool NCKAP1 association into completion of "
        "the set used by l06_cyfip1. No stable isolated tetramer implied. "
        "Borrow 1 T unit encounters and assume 2 T trimer release."
    )
    trimer: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    wave: Stock = reads_amount(U)
    abi: Stock = reads_amount(U)
    nap: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    dissociation = parameter(0.5 / T, nonnegative=True)
    association = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    finishing = parameter(1 / (U * T), nonnegative=True)
    split = cycle(rate=dissociation * trimer, per_cycle=[spend(1, trimer), form(3, chain)])
    reform = cycle(rate=association * chain * chain * chain,
                   per_cycle=[spend(3, chain), form(1, trimer)])
    build = cycle(rate=capture * chain * wave * abi,
                  per_cycle=[move(1, wave, intermediate), spend(1, chain), spend(1, abi)])
    finish = cycle(rate=finishing * intermediate * nap,
                   per_cycle=[move(1, intermediate, complete), spend(1, nap)], publish_extent=True)


trimer, chain, message, inactive, engaged, wave, abi, nap, intermediate = cohort = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_brk1_trimer", "free_brk1_chain", "wasf1_message", "wasf1_inactive_message",
        "wasf1_ribosomes", "nascent_wasf1", "wave_available_abi1", "wave_available_nckap1",
        "wasf1_abi1_brk1",
    )
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("wasf1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=wave).named("translate_wasf1"),
    BrickAssembly(trimer=trimer, chain=chain, wave=wave, abi=abi, nap=nap,
                  intermediate=intermediate, complete=partners),
    Access(pool=abi).named("wave_available_abi1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in cohort}
