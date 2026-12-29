"""Human-GEM MAR05446. PMID 16586096, human MRP4 in membrane
vesicles, apparent urate midpoint 1.5 ± 0.3 mM and Hill coefficient
1.7 ± 0.2. Use 1 mM per cytosolic U as for GLUT9. The reported
47 pmol/min/mg maximum does not calibrate turnover per pump.

MAR07691. Compare cytosolic PDE access and extracellular NT5E
turnover at varying urate. Each cAMP exported consumes one ATP,
leaves one ADP and phosphate and can yield one extracellular AMP.
MAR07692 adds cGMP exit. Compare intracellular PDE9A supply as
cAMP rises, tracking external cyclic GMP separately from AMP.
Use the common outside AMP bath as the apical compartment here.

In an optional proximal tubule pulse compare basolateral GLUT9
delivery and apical URAT1 recapture at matched XDH input with
varying surface MRP4. Sum cytosolic, apical and interstitial
urate. Debit one ATP per apical export as in the reconstruction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, function, move, parameter, reads_amount
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l10_nt5e import amp
from runs.contributions.l10_cyclase import cgmp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_urat1 import urate, urate_o
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


@function(units_of="active")
def occupied(active: Quantity, amount: Quantity, midpoint: Quantity) -> Quantity:
    weight = (max(0, amount.value) / midpoint.value) ** 1.7
    return active * (weight / (1 + weight))


class ApicalMrpFour(Component):
    source = (
        "Use Hill dependence without inferring a subunit count. "
        "Assume competition among cyclic nucleotides and cooperative urate, "
        "1 U ATP midpoint, GLUT9 1/T maximum, buffered Mg, water and protons."
    )
    active: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1.5 * U, within=(0.001, 1000))
    cyclic: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    # PMID 11447229 MRP4 vesicles, apparent 45 µM, PDE4C 1 µM/U.
    kc = parameter(45 * U, within=(0.001, 1000))
    guanyl: Stock = reads_amount(U)
    guanyl_out: Stock = reads_amount(U)
    # Same MRP4 vesicle study, 10 µM cGMP at the PDE9A scale.
    kg = parameter(10 * U, within=(0.001, 1000))
    _basal = occupied.of(active, inside, half)
    # Fraction vacant before cAMP binds. Compute using unit reference
    # to avoid dividing by enzyme abundance in an absent cohort.
    _empty = (1 * U - occupied.of(1 * U, inside, half)) / (1 * U)
    _weight = _empty * cyclic / kc
    _g = _empty * guanyl / kg
    _common = turnover * donor / (1 * U + donor) / (1 + _weight + _g)
    pump_cgmp = cycle(rate=_common * active * _g,
                      per_cycle=[move(1, guanyl, guanyl_out), move(1, donor, spent), form(1, phosphate)],
                      publish_extent=True)
    pump_camp = cycle(rate=_common * active * _weight,
                      per_cycle=[move(1, cyclic, external), move(1, donor, spent), form(1, phosphate)],
                      publish_extent=True)
    export = cycle(
        rate=_common * _basal,
        per_cycle=[move(1, inside, bath), move(1, donor, spent), form(1, phosphate)],
        publish_extent=True,
    )


class EctoHydrolysis(Component):
    source = (
        "PMID 16527902 proximal tubule cAMP-to-adenosine pathway. "
        "Use aggregate ectophosphodiesterase sites with assumed 1/T "
        "dilute processing at 1 U enzyme and buffered water."
    )
    sites: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = flow(source=substrate, target=product, rate=activity * sites * substrate, publish_total=True)


guanyl_out = cell.stock(cytosol, "cgmp_outside", U)
external = cell.stock(cytosol, "camp_outside", U)
ecto = cell.stock(cytosol, "renal_ecto_camp_pde", U)
carrier = cell.stock(cytosol, "apical_abcc4", U)
route = ApicalMrpFour(active=carrier, inside=urate, bath=urate_o, donor=atp_c,
                      spent=adp_c, phosphate=phosphate_c, cyclic=camp, external=external,
                      guanyl=cgmp, guanyl_out=guanyl_out)
parts: tuple[Component, ...] = (
    route, EctoHydrolysis(sites=ecto, substrate=external, product=amp),
    synthesis(ecto, 0 * U / T, source="Optional renal ectoenzyme pulse."),
    degradation(ecto, 0.1 / T, source="Assume same residence as MRP4."),
    synthesis(carrier, 0 * U / T, source="Conditional pre-existing renal surface cohort."),
    degradation(carrier, 0.1 / T, source="Match OAT10 illustrative surface lifetime."),
)
start: dict[Stock, Quantity] = {guanyl_out: 0 * U, carrier: 0 * U, external: 0 * U, ecto: 0 * U}
