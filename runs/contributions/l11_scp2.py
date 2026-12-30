"""SCP2 moves existing ER PI into the surface PI4P cycle.

Add free SCP2 with ER PI and ER PS to compare PI capture by PITPNA
and surface PI4P supply for ORP8. Include carrier-bound PI in the lipid
balance. SAC1 can return transferred PI4P to the original ER PI stock.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l01_pitpna import er_pi
from runs.contributions.l08_orp8 import pm_pip
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SurfacePiSupply(Component):
    source = (
        "R03 P22307-2 row 205682 (IDA). Biochemistry 42:3189 (2003), "
        "microsomal PI transfer and redistribution to the surface in "
        "L cells. Assume one cytosolic SCP2 per PI and a net forward "
        "pulse. Borrow unit capture and release times from l01_pitpna, "
        "without transferring the fold stimulation on curved membranes. "
        "PMID 23229899 supports mammalian plasma membrane PI4KA. Assume "
        "one phosphorylation per T at unit stocks. Free carrier access "
        "ceiling twice unit demand as for PITPNA."
    )
    free: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    load = cycle(
        rate=capture * free * donor,
        per_cycle=[spend(1, free), spend(1, donor), form(1, loaded)],
    )
    deliver = cycle(
        rate=release * loaded,
        per_cycle=[spend(1, loaded), form(1, free), form(1, surface)], publish_extent=True,
    )
    phosphorylate = cycle(
        rate=activity * kinase * surface * atp,
        per_cycle=[move(1, surface, product), move(1, atp, adp)], publish_extent=True,
    )


free = cell.stock(cytosol, "cytosolic_scp2", U)
loaded = cell.stock(cytosol, "scp2_pi", U)
surface = cell.stock(cytosol, "pm_pi", U)
kinase = cell.stock(cytosol, "pm_active_pi4ka", U)
transport = SurfacePiSupply(
    free=free, donor=er_pi, loaded=loaded, surface=surface, kinase=kinase,
    atp=atp_c, adp=adp_c, product=pm_pip,
)
parts: tuple[Component, ...] = (
    transport,
    # Surface PI is now spent by the PI4KA step above and by the type I
    # PIP5K1A/B step of l06b_pip5k1ab_pi5p, which takes it to PI5P instead
    # of PI4P. A pool two components spend needs one shared ceiling, and
    # it belongs with the declaration, here. No import of that module is
    # added, so nothing points back into it.
    Access(pool=surface).named("pm_pi_access"),
    synthesis(free, 0 * U / T, source="Optional carrier pulse without replenishment."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime and protection while loaded."),
    synthesis(kinase, 0.1 * U / T, source="Assume balanced surface delivery at 1 U."),
    degradation(kinase, 0.1 / T, source="Assume turnover tenfold slower than PI phosphorylation."),
)
start: dict[Stock, Quantity] = {free: 0 * U, loaded: 0 * U, surface: 0 * U, kinase: 1 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_scp2 = measured_lifetime("SCP2", free)
parts = life_scp2.renew(parts)
start.update(life_scp2.start)
