"""Hepatic bilirubin entry and sequential glucuronidation.

Human-GEM MAR05004 suggests coupled Na and CP. Leave both out given
PMID 10196162 spontaneous permeation of model bilayers and native
hepatocyte membranes. Extrapolate to ER as a replaceable hypothesis
for free bilirubin with fixed binding and buffered protonation.

Compare T4 conjugation at fixed SLC35D1 and varied biliverdin supply.
Each monoester holds one bilirubin and one glucuronate, each diester
one bilirubin and two glucuronates. Each addition releases one UDP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_blvra import bilirubin
from runs.contributions.l02_slc35d1 import lumen
from runs.contributions.l08_thyroxine import udp
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_methemalbumin import albumin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PigmentUptake(Component):
    source = (
        "MAR05005. Select passive free pigment permeation (PMID 10196162) "
        "with fixed surface area and symmetric ER-like 1/T coefficients. "
        "PMC4159128 human bilirubin model, albumin Kd 17 nM or 0.017 U "
        "at 1 micromolar/U. Assume association 2/(U T) and infer loss. "
        "Limit to one high-affinity site and a plasma cohort without "
        "concurrent ferriheme loading. No albumin crosses the membrane."
    )
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    kd = parameter(0.017 * U, within=(0.0001, 1000))
    permeability = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=association * protein * free,
                    per_cycle=[move(1, free, bound), spend(1, protein)], publish_extent=True)
    release = cycle(rate=association * kd * bound,
                    per_cycle=[move(1, bound, free), form(1, protein)], publish_extent=True)
    uptake = flow(source=free, target=cyt, rate=permeability * free, publish_total=True)
    efflux = flow(source=cyt, target=free, rate=permeability * cyt, publish_total=True)


class BilirubinHandling(Component):
    source = (
        "PMID 20668247 HEK293-expressed human UGT1A1 initial total "
        "conjugation apparent Km ~0.2 micromolar. Use as first step "
        "scale at 1 micromolar/U. Assume monoester competes equally "
        "for a second transfer, lump positional isomers. Use nominal "
        "1/T turnover, 1 U donor midpoint and equally fast membrane "
        "relaxation per direction at equal effective volumes."
    )
    enzyme: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    permeability = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(0.2 * U, within=(0.001, 1000))
    enter = flow(source=cyt, target=er, rate=permeability * cyt, publish_total=True)
    leave = flow(source=er, target=cyt, rate=permeability * er, publish_total=True)
    _rate = turnover * enzyme * donor / (1 * U + donor) / (km + er + mono)
    first = cycle(rate=_rate * er, per_cycle=[move(1, er, mono), move(1, donor, udp)], publish_extent=True)
    second = cycle(rate=_rate * mono, per_cycle=[move(1, mono, di), move(1, donor, udp)], publish_extent=True)


outside = cell.stock(cytosol, "outside_bilirubin", U)
complexed = cell.stock(cytosol, "outside_albumin_bilirubin", U)
enzyme = cell.stock(cytosol, "er_active_ugt1a1", U)
er = cell.stock(cytosol, "er_bilirubin", U)
mono = cell.stock(cytosol, "er_bilirubin_monoglucuronide", U)
di = cell.stock(cytosol, "er_bilirubin_diglucuronide", U)
parts: tuple[Component, ...] = (
    PigmentUptake(free=outside, bound=complexed, protein=albumin, cyt=bilirubin),
    Access(pool=albumin).named("external_albumin_access"),
    Access(pool=outside).named("external_bilirubin_access"),
    Access(pool=bilirubin).named("cytosolic_bilirubin_access"),
    BilirubinHandling(enzyme=enzyme, cyt=bilirubin, er=er, mono=mono, di=di, donor=lumen, udp=udp),
    Access(pool=er).named("er_bilirubin_access"),
    Access(pool=lumen).named("er_udp_glucuronate_access"),
    synthesis(enzyme, 0 * U / T, source="Optional mature hepatic UGT1A1 pulse."),
    degradation(enzyme, 0.1 / T, source="Borrow UGT1A3 mean 10 T residence."),
)
start: dict[Stock, Quantity] = {outside: 0 * U, complexed: 0 * U, enzyme: 0 * U, er: 0 * U, mono: 0 * U, di: 0 * U}
