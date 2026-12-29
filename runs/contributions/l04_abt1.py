"""Q9ULW3. PMCID PMC9977310 Fig 5 supports IGHMBP2:ABT1
association with human 47S spacer RNA and U3. Use a conditional
nucleolar cohort. Assume a 1:1 complex and preassembly on a nascent
47S before UTP-A access. Delivery timing and ATP coupling are
hypotheses. No promoter-specific Pol II activation inferred.

Compare equal IGHMBP2 at zero and unit ABT1 for precursor delivery
to UTP-A and access by UTP20. Count occupied in the pre-rRNA,
ABT1 and IGHMBP2 balances and paired in both protein totals. Only
handoff consumes one processome set and returns free paired helicase.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_utpa as early, l05_processome as ssu
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class SpacerRemodeling(Component):
    source = (
        "Borrow 2/T capture with unit partners, 2 T binary residence and "
        "1 T handoff at unit ATP and UTP-A. One effective ATP hydrolysis "
        "per productive remodeling. Assume rapid nuclear exchange."
    )
    occupied: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    handoff = cycle(rate=exchange * occupied * available * atp,
                    per_cycle=[move(1, occupied, captured), spend(1, available), form(1, paired),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


abt1, helicase, paired, occupied = (
    cell.stock(nucleus, name, U) for name in
    ("available_abt1", "nucleolar_ighmbp2", "abt1_ighmbp2", "abt1_ighmbp2_47s")
)
parts: tuple[Component, ...] = (
    CapPartner(cap=abt1, partner=helicase, occupied=paired).named("abt1_pair"),
    CapPartner(cap=early.pol.pre_rrna, partner=paired, occupied=occupied).named("abt1_spacer"),
    Access(pool=helicase).named("nucleolar_ighmbp2_access"),
    Access(pool=paired).named("abt1_pair_access"),
    Access(pool=occupied).named("abt1_47s_access"),
    SpacerRemodeling(occupied=occupied, available=ssu.available, paired=paired,
                     captured=early.captured, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(helicase, 0 * U / T, source="Only a supplied nucleolar pulse."),
    degradation(helicase, 0.1 / T, source="Borrow free nucleolar MTR4 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (abt1, helicase, paired, occupied)}
