"""Cytosolic ASNS can take nitrogen from the free ammonium pool.

Treat the ammonia-accessible fraction at fixed pH as part of the
apparent ammonium midpoint. Capture of ammonium at an effective site
limits the glutamine-driven route in l10_asns. Aspartate and ATP are
spent together on completion. No glutamate is produced by this arm.
The two nitrogens enter asparagine. AMP and PPi retain ATP phosphate.
The glutamine assay does not determine free ammonium affinity.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_aspg import asn
from runs.contributions.l01_aspg import asp
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_asns import active as enzyme
from runs.contributions.l10_exchange import atp_c as atp
from runs.contributions.l12_upb1 import ammonium
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion11372(Component):
    source = (
        "RHEA:11372. P08243, PMIDs 2564390, 2573597 and 31552298. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    asp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    asn: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    bound_11372: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * ammonium,
        per_cycle=[move(1, enzyme, bound_11372), spend(1, ammonium)],
    )
    release = cycle(
        rate=off * bound_11372,
        per_cycle=[move(1, bound_11372, enzyme), form(1, ammonium)],
    )
    convert = cycle(
        rate=turnover * bound_11372 * asp / (half + asp) * atp / (half + atp),
        per_cycle=[
            move(1, bound_11372, enzyme),
            spend(1, asp),
            spend(1, atp),
            form(1, asn),
            form(1, amp),
            form(1, ppi),
        ],
        publish_extent=True,
    )


bound_11372 = cell.stock(cytosol, "asns_ammonium_bound_ammonium_11372", U)
parts: tuple[Component, ...] = (
    Conversion11372(
        enzyme=enzyme, ammonium=ammonium, asp=asp,
        atp=atp, asn=asn, amp=amp, ppi=ppi, bound_11372=bound_11372,
    ).named("met_asns_ammonium_11372"),
    Access(pool=bound_11372, ceiling=4 / T).named("met_asns_ammonium_11372_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_11372: 0 * U,
}
