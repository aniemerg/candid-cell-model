"""Vary extracellular LOXL2 with assembled 7S nodes and fixed PXDN.
Count unmodified, oxidized, NC1-linked and doubly marked nodes once each.
A first lysine oxidation produces one peroxide and ammonium. PXDN may use
the peroxide on any eligible node. No obligate coupling or crosslink yield.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_collagen7s import node
from runs.contributions.l03_collagen_iv import collagen
from runs.contributions.l05_cp import oxygen
from runs.contributions import l11_pxdn as px
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixOxidation(Component):
    source = (
        "Q9Y4K0 RHEA:24544. PMID 27770022 supports LOXL2 action at "
        "collagen IV 7S in mouse systems. Extrapolate one accessible "
        "lysine on the modeled human alpha345 node. Track aldehyde only, "
        "without inferring a completed 7S crosslink. Water buffered. "
        "Reported 1.01 mM diaminopentane and 1.05 mM spermine Km values "
        "(PMIDs 20439985, 23319596) do not calibrate collagen. Assume "
        "0.25/T at unit oxygen and processed copper-loaded enzyme like "
        "l11_pxdn. Allow 2/T for shared extracellular pools."
    )
    enzyme: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    nodes = share(plain, capacity=ceiling * plain, grant=proportional)
    gas = share(oxygen, capacity=ceiling * oxygen, grant=proportional)
    oxidant = share(peroxide, capacity=ceiling * peroxide, grant=proportional)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    _rate = activity * enzyme * oxygen
    oxidize = cycle(rate=_rate * plain,
                    per_cycle=[move(1, plain, oxidized), spend(1, oxygen),
                               form(1, peroxide), form(1, ammonium)], publish_extent=True)
    after_nc1 = cycle(rate=_rate * linked,
                      per_cycle=[move(1, linked, both), spend(1, oxygen),
                                 form(1, peroxide), form(1, ammonium)], publish_extent=True)


active = cell.stock(cytosol, "extracellular_active_loxl2", U)
ammonium = cell.stock(cytosol, "ammonium_outside", U)
oxidized = collagen("node_345_7s_aldehyde")
both = collagen("node_345_7s_aldehyde_nc1_link")
reaction = MatrixOxidation(enzyme=active, oxygen=oxygen, peroxide=px.peroxide, ammonium=ammonium,
                           plain=node, linked=px.marked, oxidized=oxidized, both=both)
link = px.NetworkMaturation(enzyme=px.enzyme, peroxide=px.peroxide, unmarked=oxidized,
                            marked=both).named("nc1_after_7s_oxidation")
supply = synthesis(active, 0 * U / T, source="Optional extracellular LOXL2 cohort.")
loss = degradation(active, 0.05 / T, source="Borrow 20 T PXDN matrix residence.")
parts: tuple[Component, ...] = (reaction, link, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, ammonium, oxidized, both)}
