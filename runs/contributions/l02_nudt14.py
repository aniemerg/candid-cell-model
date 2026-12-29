"""Competing cytosolic NUDT14 substrates link glycogen to nucleotide salvage.

O95848 RHEA:29555, PMID 12429023 mammalian UDP-glucose hydrolysis.
O95848 and PMID 38635563 also support ADP-ribose hydrolysis. Use
only linear ADP-ribose as in NUDT5. Model a single accessible pool
of catalytic sites, permissive metal availability, buffered protons
and excess water. Relative substrate preference in cells is unknown.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_dolichol import ump
from runs.contributions.l05_adprm import adpr, r5p
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l10_glycogen import udp_glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NudixPartition(Component):
    source = (
        "Illustrative equal half-points at 1 U and equal turnover for "
        "alternate substrates. At 1 U enzyme and 1 U UDP-glucose alone "
        "match the 0.5 U/T GYS1 demand. Reuse hepatic and NUDT5 allocations."
    )
    enzyme: Stock = reads_amount(U)
    udpg: Stock = reads_amount(U)
    adpr: Stock = reads_amount(U)
    g1p: Stock = reads_amount(U)
    r5p: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    sugar_half = parameter(1 * U, within=(0.001, 1000))
    ribose_half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme / (1 + udpg / sugar_half + adpr / ribose_half)
    cleave_glucose = cycle(rate=_capacity * udpg / sugar_half,
                          per_cycle=[move(1, udpg, g1p), form(1, ump)], publish_extent=True)
    cleave_ribose = cycle(rate=_capacity * adpr / ribose_half,
                         per_cycle=[move(1, adpr, r5p), form(1, amp)], publish_extent=True)


active = cell.stock(cytosol, "active_nudt14", U)
route = NudixPartition(enzyme=active, udpg=udp_glucose, adpr=adpr, g1p=g1p, r5p=r5p, ump=ump, amp=amp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.025 * U / T, source="Assume steady 0.25 U like ADPRM."),
    degradation(active, 0.1 / T, source="Assume 10 T residence across donor pulses."),
)
# Compare GYS1 and PGM1 extent across NUDT14 supply at matched UDPG
# and ADPR inputs. One hexose or pentose phosphate and one nucleotide
# monophosphate return per event, retaining both phosphate groups.
start: dict[Stock, Quantity] = {active: 0.25 * U}
