"""MAR08443. Compare glycogen-independent glucose 1-phosphate
delivery to phosphoglucomutase at fixed nuclear NUDT5 and varying
ADP-ribose. Each tracer molecule returns one AMP and one C6 phosphate.

Cantore et al., BBA 230 (1971) 423 report ADP-glucose in human blood
cells alongside ADP-mannose. Use optional pulses without endogenous
synthesis. MAR08444 returns mannose 1-P to PMM and GDP-mannose
synthesis. Compare both sugar phosphates at fixed total tracer.
Keep this donor distinct from UDP-glucose for glycogen synthase.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l07_nudt5 import active, adpr, amp, reaction
from runs.contributions.l12_mpi import one
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlucoseRecovery(Component):
    source = (
        "Human NUDT5 JBC PII S0021925818301960 reports Mg-supported "
        "ADP-glucose turnover at pH 7. Assume rapid pore exchange "
        "as for ADP-ribose. Use remaining dimer capacity in the tracer "
        "limit, borrowing the ADP-ribose midpoint and maximum without "
        "assuming measured ADP-glucose affinity. The same study found "
        "ADP-mannose Km 83 µM at pH 7 (10 µM/U assumed) and Vmax "
        "1.5 times ADP-ribose. Use this ratio with the inherited "
        "capacity, retaining pH 8 ADP-ribose occupancy as a proxy. "
        "Limit combined tracers to negligible ADP-ribose displacement. "
        "Buffer water and H+."
    )
    dimer: Stock = reads_amount(U)
    primary: Stock = reads_amount(U)
    tracer: Stock = reads_amount(U)
    mannose: Stock = reads_amount(U)
    mannose_p: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    midpoint = parameter(0.19 * U, within=(0.001, 1000))
    _free = dimer * reaction.half / (reaction.half + primary)
    _glucose = tracer / midpoint
    _mannose = mannose / (8.3 * U)
    _available = reaction.capacity * _free / (1 + _glucose + _mannose)
    hydrolyze = cycle(
        rate=_available * _glucose,
        per_cycle=[spend(1, tracer), form(1, nucleotide), form(1, sugar)], publish_extent=True,
    )
    recover = cycle(
        rate=1.5 * _available * _mannose,
        per_cycle=[spend(1, mannose), form(1, nucleotide), form(1, mannose_p)], publish_extent=True,
    )


adpg = cell.stock(cytosol, "adp_glucose", U)
adpm = cell.stock(cytosol, "adp_mannose", U)
parts: tuple[Component, ...] = (
    GlucoseRecovery(dimer=active, primary=adpr, tracer=adpg, nucleotide=amp, sugar=g1p,
                    mannose=adpm, mannose_p=one),
)
start: dict[Stock, Quantity] = {adpg: 0 * U, adpm: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=adpg).named("bl_l10_adpg_adpg_access"),
)
