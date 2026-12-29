"""Q9UKL6 R-HSA-8873794. Human PC transfer protein structure
(PMID 12055623) supports one PC per pocket. PMID 6250569 demonstrates
net transfer between model membranes. Test reversible exchange between
two accessible interfaces, cytosolic ER and inner plasma membrane.
This pair is an illustrative topology, not established targeting.
Exclude lumenal Golgi and outer surface PC.

Compare PLD2 choline release at fixed ER PC with and without free
PCTP. Include occupied PCTP in both carrier and lipid balances. PC
from ATP8B1 enters the same inner pool and can travel back to the ER.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pitpna import er_pc
from runs.contributions.l04_atp8b1 import inner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PcExchange(Component):
    source = (
        "Assume equal accessible areas, dilute capture at the PITPNA "
        "preferred-lipid scale, and equal return probabilities with "
        "mean loaded residence 1 T. Permit free protein retirement "
        "only. Allow two pool equivalents/T before rationing."
    )
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    load_er = cycle(rate=capture * free * er, per_cycle=[move(1, free, loaded), spend(1, er)])
    load_pm = cycle(rate=capture * free * surface, per_cycle=[move(1, free, loaded), spend(1, surface)],
                    publish_extent=True)
    unload_er = cycle(rate=release * loaded, per_cycle=[move(1, loaded, free), form(1, er)])
    unload_pm = cycle(rate=release * loaded, per_cycle=[move(1, loaded, free), form(1, surface)],
                      publish_extent=True)


free = cell.stock(cytosol, "pctp_free", U)
loaded = cell.stock(cytosol, "pctp_pc", U)
route = PcExchange(free=free, loaded=loaded, er=er_pc, surface=inner)
parts: tuple[Component, ...] = (
    route,
    Access(pool=inner).named("inner_surface_pc_access"),
    Access(pool=free).named("free_pctp_access"),
    synthesis(free, 0 * U / T, source="Optional soluble protein pulse."),
    degradation(free, 0.05 / T, source="Assume 20 loaded residence times before free loss."),
)
start: dict[Stock, Quantity] = {free: 0 * U, loaded: 0 * U}
