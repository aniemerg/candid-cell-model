"""R-HSA-9038545, PMID 23496987. HepG2 LXR alpha mRNA and
protein both decrease. Select an optional human hepatic cohort.
Assume bound messages cannot initiate and may become irreversibly
inactive. Released guides can rebind. Compare miR-613 pulses at
fixed NR1H3 and ABCA1 template amounts for available ribosomes
and AGO2. Include inactive RNA in transcript equivalents. Pool
receptor import with completion, leaving ligand status unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l06_mir132 as risc, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class ReceptorSilencing(Component):
    source = "Borrow miR-449 0.25/T template inactivation and scaffold recycling."
    bound: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    loss = parameter(0.25 / T, nonnegative=True)
    silence = cycle(rate=loss * bound,
                    per_cycle=[move(1, bound, inactive), form(1, loaded), form(1, effector)])


guide, loaded, message, bound, inactive, engaged = (
    cell.stock(cytosol, key, U) for key in
    ("mir613", "ago2_mir613", "nr1h3_message", "nr1h3_mir613", "inactive_nr1h3", "nr1h3_engaged")
)
receptor = cell.stock(nucleus, "available_lxr_alpha", U)
parts: tuple[Component, ...] = (
    # One effective site, 1 T unit capture and residence as for miR-132.
    risc.Mecp2Target(guide=guide, ago2=risc.ago.ago2, loaded=loaded, effector=risc.effector,
                     message=message, bound=bound).named("nr1h3_mir613_capture"),
    Access(pool=loaded).named("mir613_loaded_access"),
    Access(pool=bound).named("nr1h3_bound_access"),
    ReceptorSilencing(bound=bound, loaded=loaded, effector=risc.effector, inactive=inactive),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=receptor).named("translate_nr1h3"),
    degradation(receptor, 0.1 / T, source="Assume 10 T lifetime as for nuclear readers."),
    # Loss and the ABCA1 corepressor hold in l04_abca1_ppara both draw on free receptor.
    Access(pool=receptor).named("lxr_alpha_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (guide, loaded, message, bound, inactive, engaged, receptor)}
