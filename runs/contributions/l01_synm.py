"""O15061, PMID 18028034. Human alpha-synemin binds vinculin
and PIP2 promotes association. Restrict to striated muscle with
preformed desmin-containing filaments. Vary exposed alpha-synemin
sites at fixed vinculin and compare paxillin tethers. Count one
site and one vinculin per link. No second filament pool is made.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_vcl import free
from runs.contributions.l05_bdkrb2 import pip2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CostamereLink(Component):
    source = (
        "Assume one accessible contact per site and nondepleting lipid "
        "facilitation. Test half the talin-contact encounter at zero "
        "lipid and the full 1/(U T) rate at saturation. Assume 1 U "
        "midpoint and 4 T contact lifetime. Exclude beta-synemin."
    )
    available: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    _fraction = (1 + lipid / (1 * U + lipid)) / 2
    dock = cycle(rate=binding * available * site * _fraction,
                 per_cycle=[move(1, site, linked), spend(1, available)], publish_extent=True)
    release = cycle(rate=off * linked, per_cycle=[move(1, linked, site), form(1, available)])


site = cell.stock(cytosol, "desmin_alpha_synemin_sites", U)
linked = cell.stock(cytosol, "alpha_synemin_vcl", U)
parts: tuple[Component, ...] = (CostamereLink(available=free, site=site, lipid=pip2, linked=linked),)
start: dict[Stock, Quantity] = {site: 0 * U, linked: 0 * U}
