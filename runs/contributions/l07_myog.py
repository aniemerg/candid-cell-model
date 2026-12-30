"""Conditional MYOG priming competes for a shared MyoD heterodimer.

R-HSA-9943571 and PMID 22569126. Select MYOD1:TCF12 as l05_mir206's
competent dimer. Borrow mouse myoblast recruitment and preactivation
H3.3 deposition. Assume HIRA delivery as in l07_chd2 with ATP cost
but without requiring prior transcription at MYOG. No direct HIRA
contact inferred. CHD2 hepatic totals and lifetimes from PMIDs 35579278
and 29449567 do not calibrate active myoblast CHD2.

Compare 0 and 0.001 U eligible MYOG promoter at limiting dimer with
equal MIR206 sites and H3.3-H4. Follow MIR206 capture, loaded HIRA
and bulk CHD2 delivery. Count one promoter in vacant, occupied,
recruited or primed. Both occupied and recruited retain one dimer,
only recruited holds CHD2. One deposited H3.3-H4 unit stays local
per primed promoter instead of entering the bulk K9 pool. Release
HIRA and both regulators at completion. Stop before differentiation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_mir206 import myod
from runs.contributions.l07_chd2 import motor, hira_bound, hira, atp_c, adp_c, phosphate_c
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class MyogSite(PromoterBinding):
    source = "R-HSA-9943571. Borrow common open fraction and 2 T residence."


class MyogRecruitment(NucleosomeContact):
    source = "PMID 22569126. Assume 1/(U T) recruitment and 2 T residence."


class LocalVariant(Component):
    source = (
        "PMID 22569126. Borrow bulk CHD2 1/(U T) delivery and 1 U "
        "ATP midpoint. One ATP is a lower bound. Water buffered."
    )
    recruited: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    deposit = cycle(rate=transfer * recruited * loaded * atp / (atp + 1 * U),
                    per_cycle=[move(1, recruited, primed), move(1, loaded, carrier),
                               move(1, atp, adp), form(1, pi), form(1, dimer), form(1, enzyme)],
                    publish_extent=True)


vacant, occupied, recruited, primed = (
    cell.stock(nucleus, "myog_" + label, U)
    for label in ("vacant", "myod_tcf12", "myod_tcf12_chd2", "h33_primed")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vacant, occupied, recruited, primed)}
parts: tuple[Component, ...] = (
    MyogSite(free=myod, vacant=vacant, bound=occupied, opened=ac.opened, closed=ac.closed),
    MyogRecruitment(reader=motor, free=occupied, bound=recruited),
    LocalVariant(recruited=recruited, primed=primed, dimer=myod, enzyme=motor,
                 loaded=hira_bound, carrier=hira, atp=atp_c, adp=adp_c, pi=phosphate_c),
    *(RemodelerAccess(pool=s).named(f"myog_access_{i}")
      for i, s in enumerate((motor, occupied, recruited), start=1)),
)
