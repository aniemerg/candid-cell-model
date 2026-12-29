"""Optional chromaffin-like granule, distinct from the VGLUT1 vesicle.

Track exchangeable acid equivalents as a driving reserve, not an absolute
pH. Each loading extent removes two units and each pump extent restores
ten. Cytosolic ATP availability therefore affects repeated loading.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_zinc import ProtonRecovery
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MonoamineStorage(Component):
    source = (
        "P54219 rows 306310 (TAS) and 306311 (IEA). Borrow two H+ per "
        "catecholamine from chromaffin transport models (PMID 6272699, "
        "bovine granule ghosts at 25 C, and PMC3019297). Count one-way "
        "storage over an initially acidic pulse, voltage implicit. Assume "
        "a linear driving reserve, consuming one proton U/T at unit inputs "
        "to match the V-ATPase recovery scale."
    )
    transporter: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    accumulate = cycle(
        rate=activity * transporter * cyt * acid,
        per_cycle=[move(1, cyt, stored), move(2, acid, displaced)], publish_extent=True,
    )


class GranuleRecovery(ProtonRecovery):
    source = (
        "Borrow l08_zinc ideal V-ATPase coupling from PMC7324285 for "
        "a dedicated chromaffin granule pool. Shared ATP, buffered phosphate."
    )


vmat = cell.stock(cytosol, "granule_active_vmat1", U)
pump = cell.stock(cytosol, "granule_active_v_atpase", U)
acid = cell.stock(cytosol, "granule_proton_reserve", U)
displaced = cell.stock(cytosol, "granule_displaced_protons", U)
cargo = cell.stock(cytosol, "available_catecholamine", U)
stored = cell.stock(cytosol, "granule_catecholamine", U)
storage = MonoamineStorage(transporter=vmat, cyt=cargo, stored=stored, acid=acid, displaced=displaced)
recovery = GranuleRecovery(pump=pump, acid=acid, displaced=displaced, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    storage, recovery,
    # DBH in l07_dbh and docking for release in l11_dopamine_release both draw on stored amine.
    Access(pool=stored).named("granule_catecholamine_access"),
    *(part for protein in (vmat, pump) for part in (
        synthesis(protein, 0 * U / T, source="Optional granule pulse without replenishment."),
        degradation(protein, 0.1 / T, source="Assume 10 T lifetime as in l08_vglut1."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vmat, pump, acid, displaced, cargo, stored)}
