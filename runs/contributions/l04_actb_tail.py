"""O43809, PMID 29276085. Follow the upstream ACTB product of
l04_cfim59. The NUDT21 dimer stays in CFIm59, returning at cleavage.
Only the additional terminal exon cohort uses this explicit route.
Exclude it from the lumped ACTB transcription supply. Assume prior
introns processed and terminal splicing complete by tail release.

Borrow the mammalian two-stage tail of l04_cpsf6 (PMC2755688) and
TAP exchange of l04_adar2. Compare NUDT21 at matched CPSF7 input for
Pol II termination and delayed ACTB reader engagement and translation.
For each upstream RNA count cut, primer, tailed, loaded or delivered
once. Every A10 primer costs 10 ATP, every completed tail 250 ATP
in total, yielding equal PPi. No hydrolysis attributed to NUDT21.

PMID 11684705. The vertebrate NUP160 complex associates with
NUP98 and supports poly(A) export. Use the l08_npc_seed route
with 32 Y complexes per new channel, each retaining one NUP160.
Compare NUP160 input at matched pore partners for ACTB ribosome
loading. Count one TAP dimer on both nuclear intermediates. Model
rapid receptor return after transit and buffered cytosolic release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_adar2 as export, l04_cfim59 as site, l04_cpsf6 as cpa
from runs.expression_inventory import actb_mrna
from runs.nuclear_inventory import cell, nucleus


class TerminalTransit(Component):
    source = "Borrow CBC-Am 0.5 T docking and passage at reference NUP98 and channel supply."
    cargo: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * cargo * receptor,
                 per_cycle=[move(1, cargo, loaded), spend(1, receptor)])
    dock = cycle(rate=export.tap.loading.docking * loaded * (resident + primed),
                 per_cycle=[move(1, loaded, docked)])
    _background = export.tap.npc.route.background
    transit = cycle(rate=export.tap.loading.transit * docked * (_background + channel) / _background,
                    per_cycle=[move(1, docked, delivered), form(1, receptor)], publish_extent=True)


primer, tailed, loaded, docked = states = tuple(
    cell.stock(nucleus, "actb_terminal_" + suffix, U) for suffix in ("a10", "a250", "tap", "docked")
)
parts: tuple[Component, ...] = (
    cpa.NuclearPolyadenylation(enzyme=cpa.papola, cut=site.upstream, primed=primer, ready=tailed,
                              binder=cpa.paxt.pabpn1, atp=cpa.energy.atp_c,
                              ppi=cpa.products.ppi).named("terminal_actb_papola"),
    TerminalTransit(cargo=tailed, receptor=export.tap.pair, loaded=loaded, docked=docked,
                    delivered=actb_mrna, resident=export.tap.resident, primed=export.tap.primed,
                    channel=export.tap.npc.channel),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

