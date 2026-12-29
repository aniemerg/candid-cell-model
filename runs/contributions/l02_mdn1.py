"""PMID 26601951, PMC4737154. Transfer yeast Rea1-dependent
Erb1-Ytm1 removal to human BOP1-WDR12 with PES1 co-release
as a simplified intact PeBoW set. PMID 27814492 supports mammalian
MDN1 recruitment to pre-60S. Assume permissive PELP1 modification.
Resolve an early remodeling cohort alongside lumped l05_pebow
cleavage. Set the latter cleavage rate to zero for exclusive routing.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_gnl2 import motor
from runs.contributions.l05_pebow import occupied, complete, rixosome, hydroxyl
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class Wdr12Extraction(Component):
    source = (
        "Use PeBoW unit capture and rixosome cleavage rates. Borrow "
        "GNL2 effective one ATP expenditure and 4/T release at 1 U ATP. "
        "Actual AAA turnover count unresolved. Buffer nuclear exchange."
    )
    motor: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    cut: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(4 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=capture * motor * particle,
                 per_cycle=[move(1, particle, engaged), spend(1, motor)])
    strip = cycle(rate=release * engaged * atp,
                  per_cycle=[move(1, engaged, exposed), form(1, recycled), form(1, motor),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)
    process = cycle(rate=cleavage * exposed * nuclease,
                    per_cycle=[move(1, exposed, cut)], publish_extent=True)


engaged = cell.stock(nucleus, "mdn1_pebow_32s", U)
exposed = cell.stock(nucleus, "32s_after_pebow_release", U)
parts: tuple[Component, ...] = (
    Access(pool=motor).named("mdn1_available_motor"),
    Access(pool=occupied).named("pebow_32s_partition"),
    Wdr12Extraction(motor=motor, particle=occupied, engaged=engaged, recycled=complete,
                    exposed=exposed, nuclease=rixosome, cut=hydroxyl,
                    atp=atp_c, adp=adp_c, pi=phosphate_c),
)
# Compare late GNL2 release during an early 32S pulse. Count one
# motor and WDR12 per engaged particle, one coding set through cleavage.
start: dict[Stock, Quantity] = {engaged: 0 * U, exposed: 0 * U}
