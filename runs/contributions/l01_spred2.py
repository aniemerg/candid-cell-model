"""With equal NRAS-GTP and phospho-RAF1 pulses vary membrane SPRED2.

An indirect route changes available SHOC2 phosphatase, hence RAF1 Ser259
retention. Site clearance alone does not measure kinase activity. Count
NRAS across free GTP, SHOC2 complex and GDP states. GDP stays bound.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l07_shoc2 import nras
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SpredRecruitment(Component):
    source = (
        "Q7Z698 row 510585 ISS. PMC8595899 SPRED2 association with "
        "neurofibromin and PMC3403010 SPRED1 membrane recruitment. "
        "Extrapolate targeting to SPRED2 and uncommitted NRAS. Assume "
        "one GAP unit per adaptor and protection after SHOC2 capture. "
        "Borrow SHOC2 reaction scale of 1 T at unit partners. Assume "
        "2 T residence and two unit demands/T for proportional sharing."
    )
    adaptor: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    gap_access = share(gap, capacity=limit * gap, grant=proportional)
    ras_access = share(loaded, capacity=limit * loaded, grant=proportional)
    # l09_nf1_spred lets the KBTBD7 ligase draw on SPRED2-held NF1 beside detachment.
    held_access = share(active, capacity=limit * active, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=capture * adaptor * gap,
                    per_cycle=[spend(1, adaptor), spend(1, gap), form(1, active)])
    detach = cycle(rate=release * active,
                   per_cycle=[spend(1, active), form(1, adaptor), form(1, gap)])
    inactivate = cycle(rate=hydrolysis * active * loaded,
                       per_cycle=[spend(1, loaded), form(1, spent), form(1, phosphate)], publish_extent=True)


adaptor = cell.stock(cytosol, "membrane_spred2", U)
nf1 = cell.stock(cytosol, "mobile_neurofibromin", U)
active = cell.stock(cytosol, "spred2_neurofibromin", U)
gdp = cell.stock(cytosol, "nras_gdp", U)
engagement = SpredRecruitment(adaptor=adaptor, gap=nf1, active=active, loaded=nras,
                              spent=gdp, phosphate=phosphate_c)
supply = synthesis(nf1, 0.05 * U / T, source="Assume delivery balancing 1 U free NF1.")
loss = degradation(nf1, 0.05 / T, source="Assume retirement of free NF1 over 20 T.")
parts: tuple[Component, ...] = (engagement, supply, loss)
start: dict[Stock, Quantity] = {nf1: 1 * U, adaptor: 0 * U, active: 0 * U, gdp: 0 * U}
