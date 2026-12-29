"""Conditional SHOC2 phosphatase assembly and a pulse of RAF1 site equivalents.

CPX-26354, ECO:0005546 (paralogy), specifies one each of GTP-loaded
NRAS, SHOC2 and PPP1CA with two retained metal ions. Human complexes
in doi:10.1038/s41586-022-04838-3 motivate cooperative assembly using
GTP-loaded RAS. Lump membrane-proximal pools into cytosol and count only
a preloaded RAS cohort with no nucleotide exchange during this interval.
Metal is included in PP1 capacity. No kinase activation is inferred.

Compare a 0.5 U pulse of available NRAS-GTP and 1 U RAF1 phosphosites
with the same sites and no NRAS pulse. Compare gross site clearance
and shared phosphate input. Released phosphate can enter GAPDH, so
remaining free phosphate need not equal the cumulative amount released.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Shoc2Capture(Component):
    source = (
        "CPX-26354. Assume effective 1 T capture at 1 U each, 2 T residence. "
        "Retain the closed structural SHOC2 cohort on this timescale."
    )
    scaffold: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(
        rate=association * scaffold * catalytic * loaded,
        per_cycle=[spend(1, scaffold), spend(1, catalytic), spend(1, loaded), form(1, active)],
    )
    dissociate = cycle(
        rate=release * active,
        per_cycle=[spend(1, active), form(1, scaffold), form(1, catalytic), form(1, loaded)],
    )


class RafSiteRemoval(Component):
    source = (
        "CPX-26354 Description, RAF1 Ser259. Assume buffered water, low "
        "occupancy and 1 T removal at 1 U complex. Omit rephosphorylation."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    remove = cycle(
        rate=activity * active * substrate,
        per_cycle=[spend(1, substrate), form(1, cleared), form(1, pi)],
        publish_extent=True,
    )


ppp1ca = cell.stock(cytosol, "free_ppp1ca", U)
shoc2 = cell.stock(cytosol, "free_shoc2", U)
nras = cell.stock(cytosol, "nras_gtp_pulse", U)
complex_n = cell.stock(cytosol, "shoc2_nras_ppp1ca", U)
raf1_p = cell.stock(cytosol, "raf1_s259p", U)
raf1 = cell.stock(cytosol, "raf1_s259_cleared", U)
start: dict[Stock, Quantity] = {
    ppp1ca: 1 * U, shoc2: 1 * U, nras: 0 * U, complex_n: 0 * U, raf1_p: 0 * U, raf1: 0 * U,
}


def branch(name: str, ras: Stock, active: Stock) -> tuple[Component, ...]:
    return (
        Shoc2Capture(
            scaffold=shoc2, catalytic=ppp1ca, loaded=ras, active=active,
        ).named("assemble_" + name),
        RafSiteRemoval(
            active=active, substrate=raf1_p, cleared=raf1, pi=phosphate_c,
        ).named("dephosphorylate_" + name),
    )


parts: tuple[Component, ...] = (
    pt.synthesis(ppp1ca, 0.05 * U / T, source="Assume supply balances basal loss."),
    pt.degradation(ppp1ca, 0.05 / T, source="Assume a 20 T free lifetime."),
    RemodelerAccess(pool=ppp1ca).named("ppp1ca_access"),
    RemodelerAccess(pool=shoc2).named("shoc2_access"),
    RemodelerAccess(pool=raf1_p).named("raf1_p_access"),
    *branch("shoc2_nras", nras, complex_n),
)
