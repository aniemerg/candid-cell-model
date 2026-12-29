"""PMID 10882074, PMC5406865. Model the activated fraction of
MYC transcription on an optional already exposed single-strand
FUSE cohort. Assume one FUBP1 and one FIR binding unit. TFIIH
action permissive until FIR capture blocks the extra output.
FUBP1 returns before FIR as torsion relaxes. Follow a single
unwinding pulse without restarting basal transcription.

Allocate at most 0.001 U of residual transcription weight. Compare
equal FUSE and FUBP1 pulses with varying FIR for MYC message, HuR
and MYC:MAX occupancy. Include activated and ternary in FUBP1 and
ternary plus retained in FIR totals. Count the site once through
closure. Existing SMURF2 disposal only accesses free FUBP1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_fubp1 as turnover, l06_elavl1 as target, transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.nuclear_inventory import cell, nucleus


class FusePulse(Component):
    source = "Assume 1 T unit capture and 1 T release steps on the existing initiation scale."
    exposed: Stock = reads_amount(U)
    fbp: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    fir: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * exposed * fbp, per_cycle=[move(1, exposed, active), spend(1, fbp)])
    repress = cycle(rate=binding * active * fir, per_cycle=[move(1, active, ternary), spend(1, fir)])
    detach = cycle(rate=release * ternary, per_cycle=[move(1, ternary, retained), form(1, fbp)])
    close = cycle(rate=release * retained, per_cycle=[move(1, retained, closed), form(1, fir)])


exposed, active, fir, ternary, retained, closed = states = tuple(
    cell.stock(nucleus, key, U) for key in (
        "myc_exposed_fuse", "myc_fuse_fubp1", "available_fir", "myc_fuse_fubp1_fir",
        "myc_fuse_fir", "myc_closed_fuse",
    )
)
parts: tuple[Component, ...] = (
    turnover.Access(pool=turnover.free).named("fubp1_access"),
    FusePulse(exposed=exposed, fbp=turnover.free, active=active, fir=fir, ternary=ternary,
              retained=retained, closed=closed),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=active, message=target.message).named("myc_fuse_template"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
