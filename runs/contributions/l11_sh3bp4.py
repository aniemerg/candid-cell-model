"""At matched diferric transferrin and AP2 input vary inactive Rag
availability. Compare STEAP3 flux and mTORC1 recruitment. Count one
SH3BP4 per new complex, one GDP-RagB and GTP-RagC per blocked unit
and the entire selected TFRC pit per occupied unit. Recover the same
detached coat and AP2 as for the unassisted route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_gator import gdp as b
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_ap2m1 import selected, internal
from runs.contributions.l11_dnm1 import active, detached
from runs.contributions.l11_gapvd1 import free as ap2
from runs.contributions.l11_rragc import gtp as c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PitOrRag(Component):
    source = (
        "Q9P0V3 PMID 16325581 SH3BP4 association with TfR pits and "
        "dynamin, PMID 22575674 SH3-dependent inactive Rag binding. "
        "Use unphosphorylated SH3BP4, hypothesize mutually exclusive "
        "contacts with rapid redistribution during low amino acid "
        "availability. Hold inactive Rag partners without exchange. "
        "Select productive low SH3BP4 regime, omit inhibition in "
        "excess. Extend to neuronal DNM1. Assume 1 T encounters, "
        "2 T residence, twofold AP2M1 scission rate and one effective "
        "GTP cycle per pit, buffered water."
    )
    factor: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    team: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    dock = parameter(1 / (U * T), nonnegative=True)
    association = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    scission = parameter(2 / (U * U * T), nonnegative=True)
    bind = cycle(rate=dock * factor * pit, per_cycle=[move(1, pit, held), spend(1, factor)])
    leave = cycle(rate=off * held, per_cycle=[move(1, held, pit), form(1, factor)])
    inhibit = cycle(rate=association * factor * small * large,
                    per_cycle=[move(1, factor, blocked), spend(1, small), spend(1, large)])
    release = cycle(rate=off * blocked,
                    per_cycle=[move(1, blocked, factor), form(1, small), form(1, large)])
    deliver = cycle(rate=scission * team * held * donor,
                    per_cycle=[move(1, held, cargo), form(1, factor), form(1, coat), form(1, adaptor),
                               move(1, donor, spent), form(1, pi)], publish_extent=True)


free = cell.stock(cytosol, "mobile_sh3bp4", U)
held = cell.stock(cytosol, "sh3bp4_ap2_epn3_tfrc_diferric", U)
blocked = cell.stock(cytosol, "sh3bp4_ragb_gdp_ragc_gtp", U)
parts: tuple[Component, ...] = (
    PitOrRag(factor=free, pit=selected, held=held, small=b, large=c, blocked=blocked, team=active,
             cargo=internal, coat=detached, adaptor=ap2, donor=gtp, spent=gdp, pi=phosphate_c),
    Access(pool=c).named("rag_c_gtp_access"),
    Access(pool=free).named("sh3bp4_access"),
    Access(pool=held).named("sh3bp4_pit_access"),
    synthesis(free, 0 * U / T, source="Optional low mobile adaptor supply."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime. Hepatocyte total half-lives "
                "23.329/22.909 h (PMID 29449567 Data 2 row 7375) cannot set neuronal T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, held, blocked)}
