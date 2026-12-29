"""An optional MYCN-MAX pulse feeds the MIR17HG cluster.

P04198. Cancer Res 69:3249 (2009), primary cerebellar neural
precursors, supports N-myc-dependent cluster expression. Select
MYCN as the family member in l05_mir93_locus only in this context.
Assume direct MAX-dependent occupancy with permissive cofactors.
Transfer the response to human as a hypothesis. Do not coactivate
the separate MYC transcription scenario by default.

Compare a small 0.001 U MIR17HG locus with zero at fixed MYCN.
Follow miR-9, free Dicer, AGO2 loading and VAPA template occupancy.
Each transcript contains one copy of each of six hairpin regions.
Count each region separately through processing. Retain miR-18a
and miR-92a without assigning targets. Other guides enter existing
pools. A bound precursor withholds one Dicer until release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l05_mir93_locus as myc, l06_vapa as guides, transcription as tx
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ClusterSite(PromoterBinding):
    source = "Borrow 1/(U T) accessible recruitment and 2 T residence. Dimer allocation in MNTRepression."


class ClusterProcessing(Component):
    source = (
        "Borrow MIR9-3 cropping and Dicer capture at 1/(U T), 1 T "
        "cleavage delay. Assume independent cropping, rapid export "
        "and one guide per hairpin. Loop, flanks and passenger implicit."
    )
    region: Stock = reads_amount(U)
    processor: Stock = reads_amount(U)
    hairpin: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    guide: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    crop = cycle(rate=k * processor * region, per_cycle=[spend(1, region), form(1, hairpin)])
    capture = cycle(rate=k * enzyme * hairpin,
                    per_cycle=[spend(1, enzyme), spend(1, hairpin), form(1, bound)])
    release = cycle(rate=off * bound, per_cycle=[spend(1, bound), form(1, enzyme), form(1, guide)])


site = cell.stock(nucleus, "mir17hg_site", U)
occupied = cell.stock(nucleus, "mir17hg_mycn_max", U)
eighteen = cell.stock(cytosol, "mir18a_guide", U)
ninety_two = cell.stock(cytosol, "mir92a_guide", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, occupied, eighteen, ninety_two)}
parts: tuple[Component, ...] = (
    ClusterSite(free=myc.dimer, vacant=site, bound=occupied, opened=ac.opened, closed=ac.closed),
)
regions = []
for label, guide in (
    ("17", guides.guide17), ("18a", eighteen), ("19a", guides.guide19),
    ("20a", guides.guide20), ("19b1", guides.guide19b), ("92a1", ninety_two),
):
    region = cell.stock(nucleus, "mir17hg_region_" + label, U)
    hairpin = cell.stock(cytosol, "mir17hg_pre_" + label, U)
    bound = cell.stock(cytosol, "mir17hg_dicer_" + label, U)
    regions.append(region)
    start.update({s: 0 * U for s in (region, hairpin, bound)})
    parts += (
        ClusterProcessing(region=region, processor=myc.processor, hairpin=hairpin,
                          enzyme=myc.dicer.active, bound=bound, guide=guide).named("mir17hg_process_" + label),
    )


class ClusterRegions(Component):
    source = "Expose six substrate regions together after an assumed 1 T maturation delay."
    primary: Stock = reads_amount(U)
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    c: Stock = reads_amount(U)
    d: Stock = reads_amount(U)
    e: Stock = reads_amount(U)
    f: Stock = reads_amount(U)
    ready = parameter(1 / T, nonnegative=True)
    expose = cycle(rate=ready * primary,
                   per_cycle=[spend(1, primary), form(1, a), form(1, b), form(1, c),
                              form(1, d), form(1, e), form(1, f)])


primary = cell.stock(nucleus, "pri_mir17hg", U)
start[primary] = 0 * U
parts += (
    myc.mnt.MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                        available=occupied, message=primary).named("mir17hg_template"),
    ClusterRegions(primary=primary, a=regions[0], b=regions[1], c=regions[2],
                   d=regions[3], e=regions[4], f=regions[5]),
)
