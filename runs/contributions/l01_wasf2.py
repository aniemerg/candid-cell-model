"""WAVE2 assembly and RII docking beside the shared WAVE1 route.

Q9Y6W5, PMID 17101133 supports WRC membership, PMID 21119216 reports
WAVE2/PKA association. Select RII-alpha per PMID 25097019. Resolve
RAC1 activation at one site as in doi:10.1038/s41467-022-33174-3.
Assume equal Arp2/3 recruitment with and without tethered RII because
PKA activity is unresolved. Do not transfer the WAVE1 occlusion rule.

Vary WASF2 at fixed BRK1, ABI1 and NCKAP1–CYFIP1 dimer. Compare
WAVE1 assembly, free RII and Arp2/3 recruitment. All complexes retain
the initial trimer, complete forms add the dimer. Both active forms
carry one RAC1-GTP, only held adds one RII dimer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l01_arp as arp
from runs.contributions.destinations import filament
from runs.contributions.l01_brk1 import abi, chain
from runs.contributions.l01_abi2 import dimer
from runs.contributions.l11_armus import rac
from runs.contributions.l12_wasf1 import rii
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WaveTwo(Component):
    source = (
        "Borrow WAVE1 1 T trimer and dimer joining at unit inputs, "
        "then 1 T RAC1 and RII capture with 2 T residence. Assume "
        "ordered reversal before RAC1 reset. Borrow RAC3 activation "
        "scale and reuse downstream filament growth."
    )
    wave: Stock = reads_amount(U)
    abi: Stock = reads_amount(U)
    brick: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    rac: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    rii: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    assemble = parameter(1 / (U * U * T), nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(0.7 / (U * U * T), nonnegative=True)
    build = cycle(rate=assemble * wave * abi * brick,
                  per_cycle=[move(1, wave, trimer), spend(1, abi), spend(1, brick)])
    finish = cycle(rate=bind * trimer * dimer,
                   per_cycle=[move(1, trimer, ready), spend(1, dimer)])
    activate = cycle(rate=bind * ready * rac, per_cycle=[move(1, ready, active), spend(1, rac)])
    reset = cycle(rate=off * active, per_cycle=[move(1, active, ready), form(1, rac)])
    dock = cycle(rate=bind * active * rii, per_cycle=[move(1, active, held), spend(1, rii)])
    leave = cycle(rate=off * held, per_cycle=[move(1, held, active), form(1, rii)])
    recruit = flow(source=free, target=recruited, rate=capture * (active + held) * free * track,
                   publish_total=True)


wave, trimer, ready, active, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_wasf2", "wasf2_abi1_brk1", "wave2_wrc", "rac1_wave2_wrc", "rac1_wave2_wrc_rii",
))
parts: tuple[Component, ...] = (
    WaveTwo(wave=wave, abi=abi, brick=chain, trimer=trimer, dimer=dimer, ready=ready, rac=rac,
            active=active, rii=rii, held=held, free=arp.free, track=filament, recruited=arp.bound),
    *(Access(pool=s).named("wave2_access_" + s.key.replace(".", "_")) for s in (abi, dimer, active, rii)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
