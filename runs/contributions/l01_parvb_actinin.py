"""Reactome R-HSA-430308. Partition assembled beta-IPP before crosslinking.

With equal ILK-LIMS2 input compare direct beta bridges and actinin-mediated
bridges. Each consumes one assembled IPP and masks two ACTB equivalents.
Bound plus crosslinked plus free dimer conserves the supplied actinin cohort.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.destinations import filament
from runs.contributions.l01_ipp import AdhesionBridges
from runs.contributions.l09_turnover import Access
from runs.contributions.l02_parvin import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AffixinRecruitment(Component):
    source = (
        "PMID 15159419 reports direct affixin CH2 binding to alpha-actinin "
        "during cell spreading. Restrict recruitment to ILK-associated PARVB "
        "in adhesion-competent cells, extrapolate to LIMS2. Assume one "
        "antiparallel dimer (PMID 10481917) per exposed site, no exchange "
        "while bridging. Borrow parvin capture and bridge release rates. "
        "Competing routes share at most twice unit capture per T."
    )
    scaffold: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    available = share(scaffold, capacity=ceiling * scaffold, grant=proportional)
    anchored_access = share(anchored, capacity=ceiling * anchored, grant=proportional)
    dock = cycle(rate=association * scaffold * dimer,
                 per_cycle=[spend(1, scaffold), spend(1, dimer), form(1, anchored)],
                 publish_extent=True)
    undock = cycle(rate=release * anchored,
                   per_cycle=[spend(1, anchored), form(1, scaffold), form(1, dimer)])


# Optional adhesion-local dimer cohort. Borrow the two-site IPP approximation
# for the two rod ends, with no additional simultaneous direct bridge.
dimer = cell.stock(cytosol, "adhesion_alpha_actinin_dimer", U)
anchored = cell.stock(cytosol, "cpx10314_actinin", U)
crosslinked = cell.stock(cytosol, "cpx10314_actinin_actb_pair", U)
parts: tuple[Component, ...] = (
    AffixinRecruitment(scaffold=free, dimer=dimer, anchored=anchored),
    AdhesionBridges(mobile=anchored, polymer=filament, bridges=crosslinked).named("actinin_ipp"),
    # IPP docking here and the CSRP1 contact in l12_csrp1_actinin both spend
    # this dimer pool, so the owner declares its one allocation policy.
    Access(pool=dimer).named("adhesion_alpha_actinin_dimer_access"),
)
start: dict[Stock, Quantity] = {dimer: 0 * U, anchored: 0 * U, crosslinked: 0 * U}
