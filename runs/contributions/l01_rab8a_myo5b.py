"""P61006 with Q9ULV0. PMID 21282656: MYO5B binds Rab8A and Rab11A
at separate tail sites. Q1300L and Y1307C lose Rab8A, Y1714E and
Q1748R lose Rab11A, and only Rab11A coupling was needed for
transferrin recycling in nonpolarized cells. In polarized intestinal
cells Rab8A coupling is needed for the brush border (Knowles 2014,
J Clin Invest, PMID 24892806) and MYO5B with both Rabs for apical
delivery of NHE3-class transporters (Vogel 2015, J Cell Biol,
PMID 26553929). Loss of MYO5B removes apical NHE3 in enterocytes
(Engevik 2018, Gastroenterology, PMID 30144427).

Recruit MYO5B to Rab8A-GTP and carry the existing internal NHE3
reserve to the existing apical exchanger pool. Enterocyte evidence
is transferred to the proximal-tubule-like NHE3 cohort already in
the cell. Rab11A is assumed permissive and is not consumed. Use the
cell's one MYO5B pool, declared for spines in l11_myo5b. A motor
on a Rab8A carrier is unavailable to the Rab11A-FIP2 GluA2 route,
and Rab8A-GTP on a motor is unavailable to JRAB, PAR3 positioning
and PKD2 delivery. The two contexts are not expected to coincide.

At fixed NHE3 reserve vary MYO5B or Rab8A-GTP. Compare apical NHE3,
Na/H exchange and SGK2-marked delivery. The pair holds one motor and
one Rab8A-GTP. The carrier also holds one NHE3. Delivery returns
both and leaves GTP hydrolysis to the shared free Rab8A reset.

PMID 35579278 EV2 Table 3 row 4821, 5e5 hepatocyte RAB8A copies, and
PMID 29449567 half-lives (RAB8A 58.7 and 54.0 h, MYO5B 60.1 and
43.9 h) are not mapped to U or T. l11_myo5b owns MYO5B loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_mast2 import carrier
from runs.contributions.l08_rabin8 import active
from runs.contributions.l08_sgk2 import reserve
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_myo5b import motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApicalMotorReturn(Component):
    source = (
        "Direction and dependence from PMIDs 21282656, 24892806, "
        "26553929 and 30144427. No rate is measured here. Assumed: "
        "1:1:1 motor, Rab8A-GTP and exchanger, 1/(U T) encounters "
        "and 2 T pair residence borrowed from the spine MYO5B route, "
        "one effective ATP per actin-dependent trip as in l11_myo5b. "
        "Slp4a, Munc18-2, VAMP7 and syntaxin 3 fusion steps are "
        "lumped into delivery. Water and protons buffered."
    )
    motor: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    trip = parameter(1 / (U * U * T), nonnegative=True)
    engage = cycle(rate=binding * motor * switch,
                   per_cycle=[move(1, motor, pair), spend(1, switch)])
    detach = cycle(rate=off * pair, per_cycle=[move(1, pair, motor), form(1, switch)])
    load = cycle(rate=capture * pair * cargo,
                 per_cycle=[move(1, cargo, loaded), spend(1, pair)])
    deliver = cycle(rate=trip * loaded * track * atp,
                    per_cycle=[move(1, loaded, surface), form(1, motor), form(1, switch),
                               move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


pair = cell.stock(cytosol, "rab8a_gtp_myo5b", U)
loaded = cell.stock(cytosol, "myo5b_rab8a_nhe3", U)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("l01_rab8a_myo5b_pair_access"),
    ApicalMotorReturn(motor=motor, switch=active, pair=pair, cargo=reserve, loaded=loaded,
                      track=filament, surface=carrier, atp=atp_c, adp=adp_c,
                      pi=phosphate_c).named("l01_rab8a_myo5b_nhe3_return"),
)
start: dict[Stock, Quantity] = {pair: 0 * U, loaded: 0 * U}
