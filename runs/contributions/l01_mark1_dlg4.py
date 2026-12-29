"""MARK1 partitions receptor-bound DLG4 between open and closed GK.

OPM-Q9P0L2-P78352. PMC3436321 identifies PAR-1 phosphorylation
of PSD-95 Ser561. PMC5625046 reports SH3-GK closure and weaker GK
partner interactions. Transfer to human MARK1 and model loss of GKAP
access as a limiting case. Assume unchanged NR2B association during
a brief closed interval, with reopening before normal receptor release
or depalmitoylation. Only existing NR2B-bound DLG4 is eligible.

Vary active MARK1 at fixed GKAP, then compare SHANK1 recruitment to
the separate pre-existing l02_shank1 reporter. Count closed and all
three GKAP states once toward NR2B and DLG4. Docked and trapped each
contain a SHANK1. Input GKAP counts competent adapter sets.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l02_shank1 import PostsynapticRetention, mobile
from runs.contributions.l07_mark1 import kinase
from runs.contributions.l08_dlg4 import retained
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GKExposure(Component):
    source = (
        "Assume freely accessible MARK1 at the postsynaptic face and "
        "low substrate occupancy. Borrow tau transfer activity, SHANK1 "
        "docking kinetics and 2/T access. Assume implicit phosphatase "
        "with the DLG4 4 T dissociation timescale. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    gkap: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    shank: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(site, capacity=limit * site, grant=proportional)
    partners = share(shank, capacity=limit * shank, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    recover = parameter(0.25 / T, nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    write = cycle(rate=activity * enzyme * receptor * atp,
                  per_cycle=[move(1, receptor, closed), move(1, atp, adp)], publish_extent=True)
    erase = cycle(rate=recover * closed, per_cycle=[move(1, closed, receptor), form(1, pi)])
    dock = cycle(rate=bind * gkap * receptor, per_cycle=[move(1, receptor, site), spend(1, gkap)])
    leave = cycle(rate=off * site, per_cycle=[move(1, site, receptor), form(1, gkap)])


closed, gkap, site, docked, trapped = (
    cell.stock(cytosol, name, U) for name in (
        "nr2b_dlg4_ps561", "available_gkap_sets", "nr2b_dlg4_gkap",
        "nr2b_dlg4_gkap_shank1", "trapped_nr2b_dlg4_gkap_shank1",
    )
)
parts: tuple[Component, ...] = (
    GKExposure(enzyme=kinase, receptor=retained, closed=closed, gkap=gkap, site=site,
               shank=mobile, atp=atp_c, adp=adp_c, pi=phosphate_c),
    PostsynapticRetention(mobile=mobile, accessible=site, docked=docked,
                          tracks=filament, retained=trapped).named("nr2b_gkap_shank1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (closed, gkap, site, docked, trapped)}
