"""O00337 RHEA:69887. PMC1665023 recombinant hCNT1 oocyte
currents support ordered sodium-first binding, uridine and thymidine
transport, and 1:1 sodium coupling measured with uridine. Extend
that coupling to thymidine and deoxyuridine (Human-GEM MAR06352).
Assume the deoxyuridine midpoint equals thymidine for this pulse.

MAR05038. PMC1665023 Fig 1 also resolves hCNT1 currents
with cytidine. Borrow uridine Na coupling.
Compare UCK2 and NT5C3A flux at fixed CD73 release with CNT3
proton-driven return. Only CNT1 uptake here consumes one Na.

MAR05040. PMID 10772724 recombinant human CNT1 in mammalian
cells gives apparent Km 59, 140 and 150 µM for uridine,
cytidine and deoxycytidine. Use these as conditional midpoints
in the Na-loaded state at 1 mM/U. Compare CDA and DCK use with
varying cytidine. Track one deoxycytidine per coupled Na.

Compare UCK1 and TK1 salvage at fixed external uridine and dTMP,
varying CNT1 versus CNT3. Sodium gain from uptake equals CNT1
extent across five substrates plus twice the Na-coupled CNT3 extent.
Follow imported deoxyuridine through TK1 back to dUMP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_nt5c import durd
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uck1 import uridine
from runs.contributions.l10_dck import dc
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l10_nt5e import dt, cytidine as external_c
from runs.contributions.l11_nt5c3a import cytidine
from runs.contributions.l11_cnt3 import inside, bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApicalPyrimidines(Component):
    source = (
        "Assume rapid equilibrium with empty, Na-bound and five fully "
        "loaded states. Borrow CNT3 scales 1 U Na, roughly 0.02 U "
        "thymidine at 1 mM/U, and 1/T saturated turnover solely for "
        "comparison. Assume short inward drive with fixed voltage."
    )
    carrier: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    uo: Stock = reads_amount(U)
    ui: Stock = reads_amount(U)
    to: Stock = reads_amount(U)
    ti: Stock = reads_amount(U)
    deo: Stock = reads_amount(U)
    dei: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    xi: Stock = reads_amount(U)
    xo: Stock = reads_amount(U)
    kd = parameter(0.02 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _na = no / (1 * U)
    _ur = uo / (0.059 * U)
    _th = to / (0.02 * U)
    _du = deo / kd
    _cy = co / (0.14 * U)
    _dc = xo / (0.15 * U)
    _bound = turnover * carrier * _na / (1 + _na * (1 + _ur + _th + _du + _cy + _dc))
    dcy = cycle(rate=_bound * _dc, per_cycle=[move(1, no, ni), move(1, xo, xi)], publish_extent=True)
    cy = cycle(rate=_bound * _cy, per_cycle=[move(1, no, ni), move(1, co, ci)], publish_extent=True)
    du = cycle(rate=_bound * _du, per_cycle=[move(1, no, ni), move(1, deo, dei)], publish_extent=True)
    ur = cycle(rate=_bound * _ur, per_cycle=[move(1, no, ni), move(1, uo, ui)], publish_extent=True)
    th = cycle(rate=_bound * _th, per_cycle=[move(1, no, ni), move(1, to, ti)], publish_extent=True)


dc_out = cell.stock(cytosol, "deoxycytidine_outside", U)
external = cell.stock(cytosol, "deoxyuridine_outside", U)
active = cell.stock(cytosol, "apical_slc28a1", U)
route = ApicalPyrimidines(carrier=active, no=sodium_out, ni=sodium_in,
                          uo=bath, ui=uridine, to=dt, ti=inside, deo=external, dei=durd,
                          ci=cytidine, co=external_c, xi=dc, xo=dc_out)
parts: tuple[Component, ...] = (
    route, Access(pool=dt).named("external_thymidine_access"),
    Access(pool=external_c).named("external_cytidine_access"),
    Access(pool=bath).named("external_uridine_access"),
    synthesis(active, 0 * U / T, source="Optional apical cohort."),
    degradation(active, 0.1 / T, source="Borrow CNT3 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, external: 0 * U, dc_out: 0 * U}
