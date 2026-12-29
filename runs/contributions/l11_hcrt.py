"""Orexin granules share CAPS2, neuronal SNAREs and NSF.

In a hypothetical HCRTR2-expressing orexin neuron compare receptor
occupancy and GNA11 exchange during a calcium pulse. Include this
docked cohort instead of the equivalent generic vesicles. Count
one A and B payload each through priming, pore opening and release.
Only orexin-A is followed into the receptor pathway in this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l11_cadps2 as dcv
from runs.contributions.l06_hcrtr2 import outside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OrexinPriming(dcv.DenseCoreRelease):
    source = (
        "O43612 PMID 9419374 neuronal secretory vesicles. Assume a "
        "preprocessed docked cohort subject to the same CADPS2 and "
        "calcium-dependent fusion as generic dense-core vesicles. "
        "Resolve a post-fusion pore before entry into fused membrane."
    )


class PeptideRelease(Component):
    source = (
        "PMID 9491897 both peptides derived from one precursor. Use "
        "one precursor equivalent per normalized granule with complete "
        "processing and matched retention. Assume 0.5 T discharge "
        "as fast as unit-input fusion. No inference of copies per vesicle."
    )
    pore: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    discharge = parameter(2 / T, nonnegative=True)
    release = cycle(rate=discharge * pore,
                    per_cycle=[move(1, pore, empty), form(1, first), form(1, second)], publish_extent=True)


docked, primed, opened, second = states = tuple(cell.stock(cytosol, name, U) for name in (
    "docked_orexin_granules", "cadps2_primed_orexin", "open_orexin_granules", "orexin_b_outside"))
parts: tuple[Component, ...] = (
    Access(pool=dcv.caps).named("caps2_priming_access"),
    Access(pool=dcv.ready).named("dense_core_snare_access"),
    Access(pool=primed).named("orexin_primed_access"),
    OrexinPriming(docked=docked, caps=dcv.caps, occupied=primed, fused=opened, signal=dcv.calcium,
                  ready=dcv.ready, cis=dcv.cis),
    PeptideRelease(pore=opened, empty=dcv.fused, first=outside, second=second),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
