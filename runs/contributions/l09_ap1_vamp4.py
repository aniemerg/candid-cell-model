"""R-HSA-432712. Select VAMP4 because PMID 14608369 reports
interaction with mu1A. Use the neuronal AP1A cohort of CLVS1.
Assume one ARRB1 and one ARF1-GTP on that sorting platform.
Select a CI-MPR carrier returned by Rab9 for the membrane partner
and one exposed M6P hydrolase for the luminal cargo. Follow only
reversible TGN occupancy before export. Compare CI-MPR reuse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_clvs1 import adaptor
from runs.contributions.l09_nagpa import exposed
from runs.contributions.l11_arf1 import active
from runs.contributions.l11_rhobtb3 import returned
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TgnSelection(Component):
    source = (
        "Assume ARF1-dependent recruitment of one AP1A and one "
        "ARRB1 with VAMP4. Aggregate recruitment at 1/T at unit "
        "partners, 1 T stay like TRIP11. Borrow unit-input NAGPA "
        "sorting rate for capture and assume the same escape time."
    )
    arf: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    arrestin: Stock = reads_amount(U)
    snare: Stock = reads_amount(U)
    platform: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    assemble = parameter(1 / (U * U * U * T), nonnegative=True)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=assemble * arf * coat * arrestin * snare,
                    per_cycle=[move(1, coat, platform), spend(1, arf),
                               spend(1, arrestin), spend(1, snare)])
    detach = cycle(rate=release * platform,
                   per_cycle=[move(1, platform, coat), form(1, arf),
                              form(1, arrestin), form(1, snare)])
    load = cycle(rate=association * platform * receptor * cargo,
                 per_cycle=[move(1, platform, bound), spend(1, receptor), spend(1, cargo)],
                 publish_extent=True)
    unload = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, platform), form(1, receptor), form(1, cargo)])


arrestin, snare, platform, bound = states = tuple(
    cell.stock(cytosol, "tgn_" + name, U) for name in
    ("arrb1", "vamp4", "ap1a_vamp4_arrb1_arf1", "ap1a_vamp4_arrb1_arf1_mpr_hydrolase")
)
parts: tuple[Component, ...] = (
    TgnSelection(arf=active, coat=adaptor, arrestin=arrestin, snare=snare, platform=platform,
                 receptor=returned, cargo=exposed, bound=bound),
    Access(pool=platform).named("tgn_vamp4_platform_access"),
    Access(pool=exposed).named("tgn_exposed_hydrolase_access"),
    Access(pool=arrestin).named("tgn_arrb1_access"),
    Access(pool=snare).named("tgn_vamp4_access"),
    *(synthesis(s, 0 * U / T, source="Optional TGN partner pulse.") for s in (arrestin, snare)),
    *(degradation(s, 0.05 / T, source="Borrow AP1A free lifetime.") for s in (arrestin, snare)),
)
# Bound retains the returned Rab9 carrier and exposed hydrolase together.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
