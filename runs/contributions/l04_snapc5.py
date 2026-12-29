"""Couple early U6 supply to SNAPC5-dependent competition with tRNA genes.

O75971 GO:0000995 IDA 76688 (PMID 9732265). Human SNAPc recognition
structures (doi:10.1038/s41467-022-34639-1) motivate promoter occupancy
before Pol III recruitment. Count SNAPC5 within intact competent complexes.
Assume equal access for the two existing Pol III forms per l04_pol3gl.
A committed unit holds one promoter, one SNAPc and one polymerase until
completion. Idle occupied promoters can unload SNAPc. No subunit turnover
over this short observation.

Reuse the 0.5 T Pol III completion time and accessibility gate from
l07_pol3, its buffered nucleotide supply, and the same illustrative
association scale for SNAPc. Supply a tenth as many U6 promoters as tRNA
promoters. Both forms add U6 to the same pool as the initial METTL16
pulse. Synthetic amounts and rates, no copy number inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import accessibility as ac
from runs.contributions import l04_mettl16 as u6, l04_pol3gl as gl, l07_pol3 as pol
from runs.nuclear_inventory import cell, nucleus


class SnapPromoter(Component):
    source = "O75971. Assume competition for occupied promoter between unloading and initiation."
    snap: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(occupied, capacity=ceiling * occupied, grant=proportional)
    bind = cycle(
        rate=loading * snap * site,
        per_cycle=[spend(1, snap), spend(1, site), form(1, occupied)],
    )
    leave = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, snap), form(1, site)],
    )


class U6Transcription(pol.PolIIITranscription):
    source = "O75971. The template carries its SNAPc through initiation and completion."


snap = cell.stock(nucleus, "competent_snapc5_complex", U)
site = cell.stock(nucleus, "unoccupied_u6_promoter", U)
occupied = cell.stock(nucleus, "snapc_u6_promoter", U)
engaged_g = cell.stock(nucleus, "u6_pol3g", U)
engaged_gl = cell.stock(nucleus, "u6_pol3gl", U)
promoter = SnapPromoter(snap=snap, site=site, occupied=occupied)
parts: tuple[Component, ...] = (
    promoter,
    *(U6Transcription(
        free=free, template=occupied, engaged=engaged, opened=ac.opened, closed=ac.closed,
        precursor=u6.early,
    ).named(name) for free, engaged, name in (
        (pol.pol3g, engaged_g, "transcribe_u6_g"), (gl.free, engaged_gl, "transcribe_u6_gl"),
    )),
)
start: dict[Stock, Quantity] = {
    snap: 1 * U, site: 0.1 * U, occupied: 0 * U, engaged_g: 0 * U, engaged_gl: 0 * U,
}
