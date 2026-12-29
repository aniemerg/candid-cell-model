"""PMID 18483486 supports direct human ZEB1 repression of the
MIR200C/MIR141 cluster in cell lines. Transfer only promoter logic
to an optional permissive epithelial context. Compare equal accessible
promoter (up to 0.001 U background weight) and CDH11 message across
nuclear ZEB1 pulses. Follow DICER1 availability and AGO2 occupancy.

Assume one effective footprint silences the cluster. Count one
ZEB1 per blocked promoter, one hairpin of each type per primary,
one returned DICER1 and one retained guide per completed cleavage.
Track miR-141 through maturation only. Assume rapid nuclear export,
discard flanks and passengers. Rates borrowed from MIR34B/C.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_dicer as d, l07_zeb1 as zeb, transcription as tx
from runs.contributions.l04_lin28b import processor
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_mir34_loci import GuideRelease
from runs.contributions.l06_cdh11 import guide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ClusterCrop200(Component):
    source = "Assume paired cropping with 1 T processing time at 1 U Microprocessor."
    enzyme: Stock = reads_amount(U)
    primary: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    crop = cycle(rate=activity * enzyme * primary,
                 per_cycle=[spend(1, primary), form(1, first), form(1, second)])


site, occupied, primary = nuclear = tuple(
    cell.stock(nucleus, "mir200c_141_" + k, U) for k in ("site", "zeb1", "primary")
)
first, second, held, other, partner = products = tuple(
    cell.stock(cytosol, k, U) for k in ("pre_mir200c", "pre_mir141", "dicer_mir200c", "dicer_mir141", "mir141_3p")
)
parts: tuple[Component, ...] = (
    zeb.ZEB1Binding(free=zeb.free, vacant=site, bound=occupied, opened=ac.opened,
                    closed=ac.closed).named("zeb1_mir200_cluster"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=site, message=primary).named("mir200c_141_output"),
    ClusterCrop200(enzyme=processor, primary=primary, first=first, second=second),
    GuideRelease(enzyme=d.active, substrate=first, held=held, product=guide).named("dice_mir200c"),
    GuideRelease(enzyme=d.active, substrate=second, held=other, product=partner).named("dice_mir141"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in nuclear + products}
