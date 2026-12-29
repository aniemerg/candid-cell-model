"""Q9NU22. PMID 26601951, PMC4737154 (Romes 2016): human MDN1 binds
the WDR12 and NLE1 UBL domains through its metal-dependent MIDAS
domain. Transfer yeast Rea1-dependent Erb1-Ytm1 removal to human
BOP1-WDR12 with PES1 co-release as a simplified intact PeBoW set.
Resolve an early remodeling cohort alongside lumped l05_pebow
cleavage. Set the latter cleavage rate to zero for exclusive routing.

PMID 27814492 (Raman 2016, human cells): SUMO on PELP1 promotes MDN1
recruitment to pre-60S, deSUMOylation releases MDN1 and PELP1, and
SENP3 inactivation traps MDN1 on the particle and blocks remodeling.
This replaces the earlier permissive PELP1 assumption. A PeBoW-bound
32S particle first takes one assembled rixosome set whose PELP1
receives one SUMO2 from charged UBC9. MDN1 docks only on that marked
particle, spends ATP to return PeBoW and stays until nucleolar SENP3
removes the tag. Editing returns MDN1 to l05_gnl2, the rixosome set
to cleavage and mature SUMO2 to charging, and leaves the particle for
ITS2 cleavage. Without SENP3 the motor and rixosome accumulate on
particles. Excess SENP3 removes marks before MDN1 arrives.

The abstract gives directions only, no rates or site occupancy. NLE1
removal stays lumped in l05_gnl2. The packet's hepatocyte values
(4.13e4 copies per cell, Niu et al. PMID 35579278; half-life 33.3 and
33.5 h, Mathieson et al. PMID 29449567, non-dividing cells) are
measured context. MDN1 supply and loss stay with l05_gnl2 and no
hour to T mapping is applied. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_gnl2 import motor
from runs.contributions.l05_pebow import occupied, complete, rixosome, hydroxyl
from runs.contributions.l07_npm1_senp3 import senp3
from runs.contributions.l09_arf import free as ubc9
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_sumo2 import charged, mature
from runs.nuclear_inventory import cell, nucleus


class PelpMarking(Component):
    source = (
        "PMID 27814492. No E3 is assigned, so any ligase is absorbed in "
        "an assumed 1/(U2 T) transfer at unit rixosome and charged UBC9, "
        "the scale of the other SUMO2 transfers here. One SUMO2 per "
        "PELP1 scaffold. Select SUMO2 only. A SUMO3 route and chains "
        "are omitted. The marked particle holds the rixosome set."
    )
    particle: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * particle * scaffold * donor,
                 per_cycle=[move(1, particle, marked), spend(1, scaffold),
                            move(1, donor, discharged)], publish_extent=True)


class Wdr12Extraction(Component):
    source = (
        "Use PeBoW unit capture and rixosome cleavage rates. Borrow "
        "GNL2 effective one ATP expenditure and 4/T release at 1 U ATP. "
        "Actual AAA turnover count unresolved. Buffer nuclear exchange. "
        "Assumed: SUMO-independent docking is zero and the motor stays "
        "on the stripped particle until the tag is removed."
    )
    motor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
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
    dock = cycle(rate=capture * motor * marked,
                 per_cycle=[move(1, marked, engaged), spend(1, motor)])
    strip = cycle(rate=release * engaged * atp,
                  per_cycle=[move(1, engaged, held), form(1, recycled),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)
    process = cycle(rate=cleavage * exposed * nuclease,
                    per_cycle=[move(1, exposed, cut)], publish_extent=True)


class PelpEditing(Component):
    source = (
        "PMID 27814492. Borrow the 1/(U T) SENP3 editing scale of "
        "l07_npm1_senp3 and reuse its nucleolar SENP3, retained as "
        "catalyst. Assumed: the three tagged states are edited alike. "
        "Each event returns the rixosome set and mature SUMO2. Water "
        "implicit. Editing before stripping returns the PeBoW particle."
    )
    protease: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    unmark = cycle(rate=activity * protease * marked,
                   per_cycle=[move(1, marked, particle), form(1, scaffold), form(1, sumo)])
    abort = cycle(rate=activity * protease * engaged,
                  per_cycle=[move(1, engaged, particle), form(1, motor),
                             form(1, scaffold), form(1, sumo)])
    finish = cycle(rate=activity * protease * held,
                 per_cycle=[move(1, held, exposed), form(1, motor),
                            form(1, scaffold), form(1, sumo)], publish_extent=True)


marked = cell.stock(nucleus, "pebow_32s_sumo2_pelp1", U)
engaged = cell.stock(nucleus, "mdn1_pebow_32s", U)
held = cell.stock(nucleus, "mdn1_32s_sumo2_pelp1", U)
exposed = cell.stock(nucleus, "32s_after_pebow_release", U)
parts: tuple[Component, ...] = (
    Access(pool=motor).named("mdn1_available_motor"),
    Access(pool=occupied).named("pebow_32s_partition"),
    Access(pool=marked).named("l02b_sumo_pelp1_32s_access"),
    Access(pool=engaged).named("l02b_mdn1_pebow_32s_access"),
    PelpMarking(particle=occupied, scaffold=rixosome, donor=charged, discharged=ubc9,
                marked=marked).named("l02b_pelp1_sumo2_mark"),
    Wdr12Extraction(motor=motor, marked=marked, engaged=engaged, held=held, recycled=complete,
                    exposed=exposed, nuclease=rixosome, cut=hydroxyl,
                    atp=atp_c, adp=adp_c, pi=phosphate_c),
    PelpEditing(protease=senp3, marked=marked, engaged=engaged, held=held, particle=occupied,
                exposed=exposed, motor=motor, scaffold=rixosome,
                sumo=mature).named("l02b_senp3_pelp1_edit"),
)
# Compare late GNL2 release during an early 32S pulse at matched SUMO2
# charging with and without SENP3. Marked holds one coding set, PeBoW,
# one rixosome set and one SUMO2. Engaged adds one motor. Held keeps
# the set, rixosome, SUMO2 and motor after PeBoW leaves. One coding
# set continues through cleavage.
start: dict[Stock, Quantity] = {s: 0 * U for s in (marked, engaged, held, exposed)}
