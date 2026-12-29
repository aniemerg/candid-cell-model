"""Optional beta-cell immature granule. Q8IWU4 RHEA:72627,
PMID 32723473. Export one cytosolic zinc in exchange for two
luminal protons. Endotext NBK279029 describes two axial Zn ions
per proinsulin hexamer. Stop at soluble assembly before processing.

Compare equal FKBP2-dependent input with and without granule ZnT8.
Count six precursors and two zinc ions per assembled particle.
Include the mobile Zn shared with other transporters and both
proton pools in their respective balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l02_fkbp2 import arrived
from runs.contributions.l08_zinc import ProtonRecovery, ZincAntiport, mobile
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GranuleStorage(Component):
    source = (
        "Assume 1 T delivery after Golgi arrival. Lump association into "
        "an effective rate bounded by both available hexamer equivalents "
        "per T. Assume 10 T dissociation. Omit partially loaded forms."
    )
    golgi: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    assembly = parameter(1 / T, nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    _protein = precursor / 6
    _metal = zinc / 2
    deliver = flow(source=golgi, target=precursor, rate=transit * golgi)
    load = cycle(rate=assembly * _protein * _metal / (1 * U + _protein + _metal),
                 per_cycle=[spend(6, precursor), spend(2, zinc), form(1, particle)],
                 publish_extent=True)
    unload = cycle(rate=release * particle,
                   per_cycle=[spend(1, particle), form(6, precursor), form(2, zinc)])


carrier, pump, acid, displaced, stored, precursor, hexamer = (
    cell.stock(cytosol, "beta_granule_" + name, U) for name in (
        "active_znt8", "v_atpase", "protons", "displaced_protons",
        "zinc", "proinsulin", "zinc_proinsulin_hexamer",
    )
)
# Borrow the ZnT2 acid-driven pulse law and ideal 10 H per 3 ATP recovery.
route = ZincAntiport(carrier=carrier, mobile=mobile, stored=stored,
                     acid=acid, displaced=displaced).named("granule_znt8")
recovery = ProtonRecovery(pump=pump, acid=acid, displaced=displaced,
                          atp=atp_c, adp=adp_c).named("beta_granule_acidification")
parts: tuple[Component, ...] = (
    route, recovery, GranuleStorage(golgi=arrived, precursor=precursor, zinc=stored, particle=hexamer),
    *(synthesis(p, 0 * U / T, source="Optional beta-cell cohort.") for p in (carrier, pump)),
    *(degradation(p, 0.1 / T, source="Borrow ZnT2 pump lifetime.") for p in (carrier, pump)),
    # Owner policy: hexamer loading here and PC1/3 conversion (l06_pcsk1_proinsulin) both take soluble proinsulin.
    Access(pool=precursor).named("beta_granule_proinsulin_access"),
)
start: dict[Stock, Quantity] = {
    carrier: 0 * U, pump: 0 * U, acid: 2 * U, displaced: 0 * U,
    stored: 0 * U, precursor: 0 * U, hexamer: 0 * U,
}
