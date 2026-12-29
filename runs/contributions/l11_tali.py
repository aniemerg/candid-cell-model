"""At matched apoA-IV, ER lipid and SAR1B compare expanded particle
secretion with collagen VII capture as TALI varies. Count a TANGO1
and one long MIA2 in each new pair. Selected also carries apoA-IV,
apoB48 and two lipid allotments. Loaded material follows l11_apoa4.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, form, parameter, reads_amount, spend
from runs.contributions.l01_mia3 import site
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_apoa4 import large, loaded, exit_route
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TaliCapture(Component):
    source = (
        "Q96PC5-3 PMID 27138255 TALI cooperates with TANGO1 to "
        "recruit ApoB lipoproteins for ER exit. Keep TALI distinct "
        "from shorter cTAGE5 in collagen transport. Select expanded "
        "apoB48 and assume one site pair releases it to SURF4 and "
        "SAR1B at coat loading. This handoff is hypothetical. Preserve "
        "the unresolved entry route in parallel, using the same coat "
        "loading scale, 1 T unit binding and 2 T dwell as for COL7."
    )
    receptor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    surf: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=binding * receptor * partner,
                 per_cycle=[move(1, receptor, pair), spend(1, partner)])
    leave = cycle(rate=off * pair, per_cycle=[move(1, pair, receptor), form(1, partner)])
    select = cycle(rate=binding * pair * particle,
                   per_cycle=[move(1, pair, selected), spend(1, particle)])
    abort = cycle(rate=off * selected, per_cycle=[move(1, selected, pair), form(1, particle)])
    export = cycle(rate=exit_route.route.capture * selected * surf * switch * coat,
                   per_cycle=[move(1, selected, loaded), form(1, pair), spend(1, surf),
                              spend(1, switch), spend(1, coat)], publish_extent=True)


free, pair, held = (
    cell.stock(cytosol, name, U) for name in ("er_tali", "er_tali_tango1", "er_tali_tango1_expanded_apob48")
)
parts: tuple[Component, ...] = (
    TaliCapture(receptor=free, partner=site, pair=pair, particle=large, selected=held,
                surf=exit_route.site, switch=exit_route.active, coat=exit_route.free, loaded=loaded),
    *(Access(pool=s).named(label) for s, label in (
        (site, "long_tango1_access"), (large, "expanded_apob48_access"), (pair, "tali_tango1_access"),
        (free, "free_tali_access"), (held, "tali_particle_access"),
    )),
    synthesis(free, 0 * U / T, source="Optional ER TALI cohort."),
    degradation(free, 0.05 / T, source="Assume free lifetime of 20 T on the ER membrane."),
)
start: dict[Stock, Quantity] = {free: 0 * U, pair: 0 * U, held: 0 * U}
