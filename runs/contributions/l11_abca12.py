"""Epidermal cohort competing with FAPP2 and GBA2 for Golgi GlcCer.

Compare equal GLTP deliveries with and without an ABCA12 pulse. Add
granule and secreted lipid to the backbone balance and follow existing
LacCer synthesis. No extracellular processing in this interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l08_gltp import golgi
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GranuleLoading(Component):
    source = (
        "Q86UK0 PMID 16007253 and PMID 17927575 human keratinocyte "
        "localization of ABCA12 and GlcCer from Golgi to lamellar "
        "granules. Treat routing as effective transport. Direct flipping "
        "and exact coupling unresolved. Assume one ATP per GlcCer, "
        "buffered solvent, one event/T with unit inputs to match FAPP2 "
        "capture and mean 1 T granule residence with permissive secretion."
    )
    pump: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    granule: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    secretion = parameter(1 / T, nonnegative=True)
    load = cycle(rate=activity * pump * lipid * atp,
                 per_cycle=[move(1, lipid, granule), move(1, atp, adp), form(1, pi)],
                 publish_extent=True)
    release = flow(source=granule, target=outside, rate=secretion * granule, publish_total=True)


active = cell.stock(cytosol, "granule_abca12", U)
granule = cell.stock(cytosol, "lamellar_granule_glccer", U)
secreted = cell.stock(cytosol, "secreted_epidermal_glccer", U)
route = GranuleLoading(pump=active, lipid=golgi, granule=granule, outside=secreted,
                       atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(active, 0 * U / T, source="Optional epidermal pulse.")
loss = degradation(active, 0.05 / T, source="Borrow FAPP2 mean lifetime of 20 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, granule: 0 * U, secreted: 0 * U}
