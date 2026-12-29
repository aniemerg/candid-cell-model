"""Cortical EFA6A uses the same PI(4,5)P2 needed by AP2.

At matched ARF6-GDP vary F-actin and compare AP2 handoff with PIP2
availability. Include membrane EFA6A in PIP2 totals. Count a free GDP
for each GTP loaded onto ARF6, including AP2-bound ARF6 in its total.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l02_arap2 import active, mobile
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CorticalExchange(Component):
    source = (
        "A5PKW4 PMID 18490450 EFA6 PH-domain lipid and filament binding, "
        "PMID 23603394 ARF6 recruitment in HeLa. Assume one PIP2 per "
        "local GEF, nondepleting actin contacts up to doubling residence "
        "at high filament stock. Borrow CYTH1 association and off rates "
        "and single substrate exchange law. SPR apparent affinity ~0.5 "
        "micromolar does not map to membrane U."
    )
    soluble: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(2 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * soluble * lipid, per_cycle=[move(1, soluble, local), spend(1, lipid)])
    detach = cycle(rate=off * local * (half + actin) / (half + 2 * actin),
                   per_cycle=[move(1, local, soluble), form(1, lipid)])
    exchange = cycle(rate=turnover * local * donor * resting / (half + resting),
                     per_cycle=[move(1, resting, loaded), move(1, donor, displaced)], publish_extent=True)


free = cell.stock(cytosol, "soluble_efa6a", U)
local = cell.stock(cytosol, "pip2_efa6a", U)
parts: tuple[Component, ...] = (
    CorticalExchange(soluble=free, lipid=pip2, local=local, actin=filament, resting=mobile,
                     loaded=active, donor=gtp, displaced=gdp).named("psd_corticalexchange"),
    Access(pool=free).named("efa6a_recruitment_or_loss"),
    synthesis(free, 0 * U / T, source="Optional PSD-expressing cohort."),
    degradation(free, 0.1 / T, source="Assume soluble lifetime of 10 T, protected when membrane-bound."),
)
start: dict[Stock, Quantity] = {free: 0 * U, local: 0 * U}
