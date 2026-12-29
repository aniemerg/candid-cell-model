"""R-HSA-165726, PMID 15809305. First transfer owned by l05_bdnf_s6.

PMC3048750 mammalian RPS6 analysis supports ordered modification of
Ser235/236/240/244. Resolve phosphate count only. Treat the existing
single mark from S6K1, S6K2 or RSK as an eligible early site. Allow
the same active S6K1 to add up to three further phosphates one at a
time. No inference of obligatory priming or enhanced translation.
Each stage can enter shared readiness with one spare 60S. Count the
phosphates carried out by multiplying each reservation extent by its
corresponding site count. ATP becomes ADP once per additional transfer.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, move, reads_amount, spend
from runs.contributions import l05_bdnf_s6 as kinase, l06_s6k2_rps6 as s6
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdditionalSite(Component):
    source = "Borrow first-site S6K1 1/(U² T) for each unresolved subsequent encounter."
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = cycle(rate=kinase.signal.phosphorylation * active * substrate * atp,
                     per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


class MarkedReservation(Component):
    source = "Retain the 2/(U T) pairing law regardless of phosphate count."
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    reserve = cycle(rate=s6.ss.supply.pairing * small * large,
                    per_cycle=[move(1, small, ready), spend(1, large)], publish_extent=True)


series = (s6.marked, *(cell.stock(cytosol, f"rps6_{i}p_unpaired_40s", U) for i in (2, 3, 4)))
parts: tuple[Component, ...] = tuple(
    part for i, (before, after) in enumerate(zip(series, series[1:]), 2)
    for part in (
        Access(pool=before).named(f"rps6_{i-1}p_access"),
        AdditionalSite(active=kinase.active, substrate=before, product=after,
                       atp=s6.atp_c, adp=s6.adp_c).named(f"s6k1_site_{i}"),
        MarkedReservation(small=after, large=s6.ss.spare, ready=s6.waiting).named(f"reserve_s6_{i}p"),
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in series[1:]}
