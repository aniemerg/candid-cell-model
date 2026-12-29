"""MAR05989. Resolve a minor proton-linked route on surface DMT1,
distinct from ZIP uptake and from endosomal DMT1. Restrict to a
common acidic external bath under inward drive. H equivalents
proxy availability, without identifying absolute pH or charge.

At fixed zinc and proton supply vary external Fe(II) and compare
ZIP4 retrieval and lysosomal zinc loading. Each entry transfers
one free zinc and one external proton to their cytosolic pools.
Account for iron as two atoms per l01_dmt1 load when calculating
remaining carrier turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l01_dmt1 as dmt
from runs.contributions.l09_zip4 import mobile, outside
from runs.contributions.l10_mct1 import h_in, h_out


class SecondaryZinc(Component):
    source = (
        "PMID 22736759 human DMT1 in oocytes favors iron over zinc "
        "and zinc only weakly competes. Give l01_dmt1 requests priority "
        "at their default weights and 1/T turnover. Assume 10 U zinc "
        "midpoint like vanadyl and 1 U proton half-response. One proton "
        "per zinc per GEM is illustrative, not a measured coupling."
    )
    sites: Stock = reads_amount(U)
    iron: Stock = reads_amount(U)
    vanadyl: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    buffered: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    iron_half = parameter(1 * U, within=(0.001, 1000))
    zinc_half = parameter(10 * U, within=(0.001, 1000))
    _free = iron_half / (iron_half + iron + 0.1 * vanadyl)
    uptake = cycle(
        rate=turnover * sites * _free * bath / (zinc_half + bath) * acid / (1 * U + acid),
        per_cycle=[move(1, bath, cyt), move(1, acid, buffered)], publish_extent=True,
    )


parts: tuple[Component, ...] = (
    SecondaryZinc(sites=dmt.active, iron=dmt.ferrous, vanadyl=dmt.outside,
                  bath=outside, cyt=mobile, acid=h_out, buffered=h_in),
)
start: dict[Stock, Quantity] = {}
