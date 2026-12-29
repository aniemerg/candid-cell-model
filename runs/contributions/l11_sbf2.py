"""Compare late endosomal SNARE assembly and integrin uptake
with the same GDP-RAB21 and internal VAMP8 pulses. Include carrier
in both totals and empty in RAB21 and SBF2. One Pi per arrival.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dennd5a import RabThirtyNineExchange
from runs.contributions.l11_varp import resting, active, gtp, gdp, phosphate_c
from runs.contributions.l11_stx8 import recycled, vamp8
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SbfExchange(RabThirtyNineExchange):
    source = (
        "Q86WG5 PMID 20937701 RAB21 exchange. PMID 25648148 HeLa "
        "nutrient-responsive MTMR13 recruitment. Supply only active "
        "endosomal SBF2. Borrow DENND5A 1/(U T) steps separating "
        "GDP release and GTP capture. VARP shares GDP substrate."
    )


class SortVamp(Component):
    source = (
        "PMID 25648148 RAB21-dependent VAMP8 endolysosomal traffic. "
        "Assume post-PICALM internal VAMP8 accessible to this additional "
        "route alongside basal STX8-module delivery. Assign one GTP-RAB21 "
        "per cargo with integrin encounter 0.5/(U T) and 1 T transit. "
        "Lump GAP reset with delivery, water buffered. Stop at common "
        "late endosomal VAMP8 before partner selection."
    )
    switch: Stock = reads_amount(U)
    reset: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    select = cycle(rate=binding * switch * cargo,
                   per_cycle=[move(1, cargo, carrier), spend(1, switch)])
    arrive = cycle(rate=transit * carrier,
                   per_cycle=[move(1, carrier, delivered), form(1, reset), form(1, pi)],
                   publish_extent=True)


gef, empty, carrier = (cell.stock(cytosol, name, U) for name in (
    "active_endosomal_sbf2", "sbf2_nucleotide_free_rab21", "rab21_gtp_vamp8"))
parts: tuple[Component, ...] = (
    SbfExchange(gef=gef, resting=resting, empty=empty, active=active, gdp=gdp, gtp=gtp),
    SortVamp(switch=active, reset=resting, cargo=recycled, carrier=carrier,
             delivered=vamp8, pi=phosphate_c),
    Access(pool=resting).named("rab21_gdp_access"),
    Access(pool=recycled).named("recycled_vamp8_access"),
    synthesis(gef, 0 * U / T, source="Optional endosome-associated SBF2 cohort."),
    degradation(gef, 0.1 / T, source="Borrow VARP 10 T lifetime for free SBF2."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (gef, empty, carrier)}
