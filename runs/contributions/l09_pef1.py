"""PMID 27716508. PEF1 and ALG-2 cooperate in Ca-dependent
recognition of SEC31 by CUL3-KLHL12 and promote collagen export.
Use the cartilage cohort as a conditional large cargo. Assume each
available COPII slot carries an accessible SEC31A as in l08_sec13.
One transfer commits the slot to selective type II transport through
this pulse. Include marked and loaded in coat and ubiquitin totals.
No increase in the number of slots or assumption about vesicle size.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l02_col2a1 import folded, golgi
from runs.contributions.l09_spop import Assembly, core_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged, e2
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoatMark(Component):
    source = (
        "Select prepaired PEF1 ALG-2 and charged UBE2D as an illustrative "
        "donor. Assume rapid co-adaptor occupancy, 1 U midpoint for both "
        "free Ca and pair, negligible sequestration. Borrow 1 T transfer "
        "at unit ligase and donor with saturating co-adaptor. No reversal "
        "during the pulse. Borrow ordinary COPII kinetics for marked slots, "
        "so the advantage comes from relief of cargo competition alone."
    )
    pair: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _gate = ca / (1 * U + ca) * pair / (1 * U + pair)
    mark = cycle(rate=activity * ligase * coat * donor * _gate,
                 per_cycle=[move(1, coat, marked), move(1, donor, idle)], publish_extent=True)


pair, adaptor, active, marked, loaded, outbound = (
    cell.stock(cytosol, name, U) for name in (
        "pef1_pdcd6_pair", "klhl12_sets", "active_crl3_klhl12",
        "copii_sec31a_ub", "copii_sec31a_ub_procollagen_ii", "pef1_procollagen_ii_outbound",
    )
)
parts: tuple[Component, ...] = (
    Assembly(core=core_c, adaptor=adaptor, active=active).named("assemble_klhl12"),
    synthesis(adaptor, 0 * U / T, source="Optional KLHL12 sets."),
    degradation(active, 0.1 / T, source="Borrow 10 T assembled CRL3 lifetime."),
    CoatMark(pair=pair, ca=calcium, ligase=active, coat=free, marked=marked, donor=charged, idle=e2),
    Access(pool=folded).named("pef1_procollagen_ii_access"),
    Budding(cargo=folded, capacity=marked, loaded=loaded, outbound=outbound,
            arrived=golgi).named("pef1_type_ii_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, adaptor, active, marked, loaded, outbound)}
