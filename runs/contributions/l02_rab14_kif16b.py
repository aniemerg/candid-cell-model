"""UPB-P61106-Q96L93. Rab14-GTP is the adaptor that puts KIF16B on
FGFR carriers leaving the Golgi.

PMID 21238925 (mouse embryos and cultured cells): KIF16B binds
Rab14-GTP directly on FGFR-containing vesicles and carries them
toward the plasma membrane; Kif16b loss or Rab14-GDP overexpression
impairs FGFR transport and FGF signalling. PMID 16034420 is the
PI3P-dependent early endosome role of KIF16B that l01_kif16b
already follows for TFRC. Transfer from mouse FGFR2 to the human
FGFR2c cohort is assumed.

Coded here: one Golgi-derived FGFR2c carrier of l06_fgfr2c loads
one active KIF16B and one endosomal Rab14-GTP of l11_rab14, travels
on microtubule polymer for one ATP, and delivers the receptor to
the surface pool, returning motor and Rab14 still GTP-bound. The
unassisted 1/T delivery in l06_fgfr2c stays, so the motor route
adds to it and its size relative to that bypass is not measured.
A loaded motor is absent from TFRC return, and a loaded Rab14 from
ADAM10 return, GLUT4 and RUFY1 routes and from GTP hydrolysis.
Hepatocyte RAB14 half-lives 89.403 and 89.008 h (PMID 29449567,
Data 2 row 3802) set no loss here. Rab14 turnover stays with its
owner. Nothing happens without FGFR2c message, KIF16B and Rab14-GTP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_kif16b import motor
from runs.contributions.l06_fgfr2c import carrier, receptor
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rab14 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Rab14MotorDelivery(Component):
    source = (
        "PMID 21238925. One Rab14-GTP and one KIF16B per carrier. "
        "Borrow the l01_kif16b scales: 1 T loading and travel at "
        "unit inputs, 2 T escape before delivery, one ATP budget "
        "unit per trip. No distance or velocity inferred. Rab14 is "
        "assumed to keep its GTP while on the carrier."
    )
    rab: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=capture * cargo * motor * rab,
                 per_cycle=[move(1, cargo, moving), spend(1, motor), spend(1, rab)])
    abort = cycle(rate=escape * moving,
                  per_cycle=[move(1, moving, cargo), form(1, motor), form(1, rab)])
    deliver = cycle(rate=transit * moving * track * atp,
                    per_cycle=[move(1, moving, surface), form(1, motor), form(1, rab),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


moving = cell.stock(cytosol, "rab14_gtp_kif16b_fgfr2c", U)
parts: tuple[Component, ...] = (
    Rab14MotorDelivery(rab=active, motor=motor, cargo=carrier, moving=moving, track=polymer,
                       surface=receptor, atp=atp_c, adp=adp_c,
                       pi=phosphate_c).named("l02_rab14_kif16b_fgfr2c_delivery"),
    Access(pool=moving).named("l02_rab14_kif16b_fgfr2c_access"),
)
# Moving counts one receptor, one KIF16B and one Rab14 with its GTP.
start: dict[Stock, Quantity] = {moving: 0 * U}
