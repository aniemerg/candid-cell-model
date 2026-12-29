"""FGF19 receptor occupancy enhances LRH-1 masking via PKC-zeta.

OPM-O95750-Q15466. PMC3743497 Fig 6 supports increased SHP/LRH-1
interaction and T55-dependent repression in hepatic systems. FGF19
signals through the existing hepatic receptor cohort. Approximate the
active nuclear fraction of competent PKC-zeta by rapid response to
occupancy, leaving upstream intermediates implicit. Fold permissive
R57 methylation context into the change in capture, without counting
methylation events or assuming a second modification on every chain.

At fixed FXR output and recipient receptor compare CYP7A1 delivery
with and without ligand. One ATP per acquired T55 mark. Count one
LRH-1 per pair, one SHP in all free and paired forms. Retain phosphate
through binding and release and retire it with free marked SHP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_fgf19 import occupied, atp_c, adp_c
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_fxr import ShpMask, shp, lrh1
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class HepaticPkcz(Component):
    source = (
        "PMC3743497. Borrow FGFR4 relay half-response 1 U and "
        "unit kinase rate 1/(U² T). Assume fast ATP exchange."
    )
    receptor: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * T), nonnegative=True)
    _active = competent * receptor / (1 * U + receptor)
    tag = cycle(rate=rate * _active * client * atp,
                per_cycle=[move(1, client, tagged), move(1, atp, adp)], publish_extent=True)


pkcz = cell.stock(nucleus, "fgfr4_responsive_prkcz", U)
tagged = cell.stock(nucleus, "t55p_nr0b2", U)
held = cell.stock(nucleus, "t55p_nr0b2_nr5a2", U)
parts: tuple[Component, ...] = (
    HepaticPkcz(receptor=occupied, competent=pkcz, client=shp, tagged=tagged, atp=atp_c, adp=adp_c),
    # Assume twofold encounter gain with unchanged 2 T mean residence.
    ShpMask(reader=tagged, free=lrh1, bound=held, association=2 / (U * T)).named("t55p_shp_mask"),
    RemodelerAccess(pool=tagged).named("t55p_shp_access"),
    synthesis(pkcz, 0 * U / T, source="Optional responsive hepatic kinase input."),
    degradation(pkcz, 0.1 / T, source="Borrow free SHP 10 T lifetime."),
    degradation(tagged, 0.1 / T, source="Hold free SHP loss constant to isolate recruitment."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pkcz, tagged, held)}
