"""OPM-P62753-P19634. The kinase is p90RSK, not ribosomal
protein S6. PMID 11279064, serum-stimulated hamster fibroblasts,
links NHE1 Ser703 marking and 14-3-3 binding to activation.
Use shared YWHAZ as one representative binding unit as in MITF.
Restrict to alternative single marks during the short pulse.
Assume protection while bound and turnover only from free NHE1.

Compare MCT proton supply and FOXO3 access to YWHAZ at equal
surface pulse with varying active ERK. Count one surface site per
state and one YWHAZ per protected site. One ATP per S703 mark
and one Pi per removal. Each Na entry exports one proton.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_foxo3 import ywhaz
from runs.contributions.l06_rsk_riok2 import rsk, erk, atp_c, adp_c, phosphate_c
from runs.contributions import l08_nhe1 as nhe
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceRegulation(Component):
    source = (
        "Borrow RIOK2 0.1 U ERK half-response and dilute RSK transfer. "
        "Assume 1 T docking at unit scaffold, 2 T residence and "
        "1 T exposed mark lifetime with phosphatase and water buffered."
    )
    competent: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    _active = competent * signal / (0.1 * U + signal)
    mark = cycle(rate=transfer * _active * free * atp,
                 per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)
    bind = cycle(rate=capture * scaffold * marked,
                 per_cycle=[move(1, marked, held), spend(1, scaffold)], publish_extent=True)
    detach = cycle(rate=release * held, per_cycle=[move(1, held, marked), form(1, scaffold)])
    erase = cycle(rate=reset * marked, per_cycle=[move(1, marked, free), form(1, pi)])


class ProtectedExchange(nhe.MarkedExchange):
    source = "Assume twofold capacity as for Ser648, only during YWHAZ occupancy."


marked = cell.stock(cytosol, "surface_nhe1_pser703", U)
held = cell.stock(cytosol, "surface_nhe1_pser703_ywhaz", U)
parts: tuple[Component, ...] = (
    SurfaceRegulation(competent=rsk, signal=erk, free=nhe.active, marked=marked,
                      scaffold=ywhaz, held=held, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=marked).named("exposed_nhe1_s703_access"),
    nhe.SurfaceExchange(carrier=marked, ni=nhe.sodium_in, no=nhe.sodium_out,
                        hi=nhe.h_in, ho=nhe.h_out).named("unbound_nhe1_s703"),
    ProtectedExchange(carrier=held, ni=nhe.sodium_in, no=nhe.sodium_out, hi=nhe.h_in, ho=nhe.h_out).named("rsk_nhe1_protectedexchange"),
)
start: dict[Stock, Quantity] = {marked: 0 * U, held: 0 * U}
