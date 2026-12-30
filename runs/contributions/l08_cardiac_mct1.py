"""Human-GEM MAR05411. doi:10.1038/s41586-026-11182-3,
cardiac mitochondrial MCT1 and matrix LDHB, mouse functional
evidence and human myocardial localization. Conditional cardiac
pulse only. No partition from whole-hepatocyte MCT1 data.

MAR08513. PMC2270204 reports MCT1 D-lactate Km >60 mM in
oocytes. Use 70 U as a low-affinity scenario at 1 mM/U, assuming
the mitochondrial cohort retains this specificity. Compare LDHD
access after matrix HAGH delivery as L-lactate competes. Count
D-lactate separately across both faces, with rapid outer membrane
exchange as in l03_ldhd. Only L-lactate enters LDHB here.

MAR05016. Conditional cardiac ketone use. PMID 8557697 rat
hepatocyte surface L-3-hydroxybutyrate Km 12.7 mM is only a
scale for an assumed 12.7 U midpoint for the R form at 1 mM/U.
Neither human mitochondrial affinity nor fraction of ketone
transport attributable to this protein established. Compare BDH1
NADH formation with rising lactate input. Sum R-3-hydroxybutyrate
across compartments plus acetoacetate equivalents.

At fixed MPC compare PDC substrate and respiratory NADH as
matrix LDHB varies. Transport conserves lactate across faces,
spending one gradient unit per net entry. Oxidation converts one
lactate to one pyruvate, reducing one NAD. Buffer chemical protons.
No cytosolic NAD transfer. Assume low product loading and rapid
PDC and respiratory consumption over the oxidation pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bdh1 import hydroxy
from runs.contributions.l03_hagh import acid as d_c
from runs.contributions.l03_matrix_hagh import acid as d_m
from runs.contributions.l09_turnover import Access
from runs.contributions.l03_pdk4 import gradient, nad, nadh, substrate
from runs.contributions.l06_ldh4 import lactate
from runs.expression_inventory import matrix, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CardiacLactate(Component):
    source = (
        "Rapid outer membrane passage. Borrow 3.5 U lactate midpoint "
        "from peroxisomal MCT1, 2/T capacity and 8 U gradient reference "
        "from MPC. Assume equal volumes, symmetric substrate occupancy "
        "and buffered matrix protons. Treat gradient as finite drive "
        "units, not measured pH. Match LDHBx unit-input oxidation scale."
    )
    transporter: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    dc: Stock = reads_amount(U)
    dm: Stock = reads_amount(U)
    bc: Stock = reads_amount(U)
    bm: Stock = reads_amount(U)
    b_half = parameter(12.7 * U, within=(0.001, 1000))
    d_half = parameter(70 * U, within=(0.001, 1000))
    turnover = parameter(2 / T, nonnegative=True)
    half = parameter(3.5 * U, within=(0.001, 1000))
    reference = parameter(8 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _weight = half / d_half
    _ketone = half / b_half
    _load = half + cyt + local + _weight * (dc + dm) + _ketone * (bc + bm)
    _scale = turnover * transporter / _load / (drive + reference)
    bhb_in = cycle(rate=_scale * _ketone * bc * drive,
                   per_cycle=[move(1, bc, bm), spend(1, drive)], publish_extent=True)
    bhb_out = cycle(rate=_scale * _ketone * bm * reference,
                    per_cycle=[move(1, bm, bc), form(1, drive)], publish_extent=True)
    d_uptake = cycle(rate=_scale * _weight * dc * drive,
                     per_cycle=[move(1, dc, dm), spend(1, drive)], publish_extent=True)
    d_release = cycle(rate=_scale * _weight * dm * reference,
                      per_cycle=[move(1, dm, dc), form(1, drive)], publish_extent=True)
    uptake = cycle(rate=_scale * cyt * drive,
                   per_cycle=[move(1, cyt, local), spend(1, drive)], publish_extent=True)
    release = cycle(rate=_scale * local * reference,
                    per_cycle=[move(1, local, cyt), form(1, drive)], publish_extent=True)
    oxidize = cycle(rate=activity * enzyme * local * oxidized,
                    per_cycle=[move(1, local, keto), move(1, oxidized, reduced)], publish_extent=True)


carrier = cell.stock(matrix, "inner_membrane_mct1", U)
enzyme = cell.stock(matrix, "active_ldhb_tetramer", U)
local = cell.stock(matrix, "l_lactate", U)
bhb = cell.stock(cytosol, "r_3_hydroxybutyrate", U)
route = CardiacLactate(transporter=carrier, enzyme=enzyme, cyt=lactate, local=local,
                       drive=gradient, keto=substrate, oxidized=nad, reduced=nadh, dc=d_c, dm=d_m,
                       bc=bhb, bm=hydroxy)
parts: tuple[Component, ...] = (
    Access(pool=hydroxy).named("matrix_r_3_hydroxybutyrate_access"),
    route, Access(pool=d_c).named("cytosolic_d_lactate_access"),
    *(process for pool in (carrier, enzyme) for process in (
        synthesis(pool, 0 * U / T, source="Optional mature cardiac mitochondrial pulse."),
        degradation(pool, 0.05 / T, source="Borrow illustrative organelle MCT1 residence."),
    )),
)
start: dict[Stock, Quantity] = {bhb: 0 * U, carrier: 0 * U, enzyme: 0 * U, local: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_ldhb = measured_lifetime("LDHB", enzyme)
parts = life_ldhb.renew(parts)
start.update(life_ldhb.start)
