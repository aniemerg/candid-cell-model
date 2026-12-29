"""Q5SRI9 MANEA, continued. Where does the endomannosidase product go?

l02_manea makes Man8 isomer A in the Golgi from cargo that left the
ER still carrying one glucose, and stops there. PMID 15760709 shows
the human enzyme is an active Golgi endo-alpha1,2-mannosidase.
Removing Glc-Man from the A arm leaves three alpha1,2 mannoses, one
on each arm, the usual substrates of Golgi mannosidase I. Classical
rat liver work on this bypass found Man8A trimmed onward to
complex-type glycans, which is borrowed here.

Pass Man8A to the shared MAN1A1 and release three mannoses to reach
the protein Man5 that MGAT1 primes. The bypass now adds to MGAT1
entry beside the glucosidase route, and draws on the same MAN1A1.
Cargo identity merges into the shared Man5 pool. MAN1A2 and MAN1C1
are given no activity on this isomer because none was measured.

Measured context, not mapped to U: hepatocyte MANEA 2.32e4 total
copies per cell (PMID 35579278, estimated median of 3), between
MAN1C1 at 7.47e3 and MAN1A2 at 65500 in the same table. Totals do
not give active Golgi enzyme, so l02_manea keeps its 1 U.
Per glycan the bypass now releases one Glc-Man and three mannoses.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_loop_export import CisGolgiMannose, active as man1a1, golgi_sugar, m5
from runs.contributions.l02_manea import m8a


class Man8ATrim(CisGolgiMannose):
    source = (
        "Borrow the grouped MAN1A1 step of l02_loop_export: three "
        "successive cuts as one 3 T delay at unit enzyme, dilute "
        "substrate. Isomer A is assumed to be handled like isomer B. "
        "Water and calcium buffered. Enzyme read and retained."
    )


parts: tuple[Component, ...] = (
    Man8ATrim(enzyme=man1a1, substrate=m8a, product=m5, sugar=golgi_sugar).named("l02_manea_man8a_trim"),
)
# Vary glucosidase II against MANEA at fixed ER input and compare
# MGAT1 priming from each route. No new stock is declared here.
start: dict[Stock, Quantity] = {}
