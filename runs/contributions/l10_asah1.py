"""MAR20097 RHEA:41292. Resolve acid hydrolysis in the lysosome.

Compare a separate C12 ceramide pulse at fixed GBA1 and GALC delivery.
Count one sphingoid base and one fatty acid per hydrolysis, including
exported fractions. Only C12 contributes to identified laurate. Vary
SK1 independently to follow the accessible fraction into S1P.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_arsa import product as galcer
from runs.contributions.l09_galc import lipid, active as galc, sugar
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_naaa import capacity, route
from runs.contributions.l09_sphingosine import lipid as accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GalactosylBaseSalvage(Component):
    source = (
        "MAR00914 P54803. PMID 31527255 supports ASAH1 deacylation "
        "of GalCer in mouse and cellular studies. Transfer only the "
        "reaction identity to normal human lysosomal turnover. Assume "
        "a trace branch with 1% of ceramide turnover, buffered water, "
        "and dilute psychosine with l09_galc scale 1/T at unit GALC. "
        "Both orders of glycoside and amide cleavage give one each "
        "of galactose, fatty acid and sphingosine. Compare sugar export "
        "timing and SK1 supply at fixed ARSA delivery."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * enzyme * substrate,
                      per_cycle=[move(1, substrate, base), form(1, sugar)], publish_extent=True)


class AcidCeramidase(Component):
    source = (
        "Q13510 PMC5330250. Assume mature alpha/beta ASAH1, acidic lumen, "
        "available saposin and water. Borrow GALC 1 U midpoint and 1/T "
        "maximum with equal access for d18:1 mixed and C12 cohorts. "
        "PMC6385812 indicates limited S1P formation from lysosomal base. "
        "Assume slow 0.05/T net appearance at SK1 during a short pulse. "
        "Borrow NAAA conditional fatty acid traffic for laurate only, "
        "without assuming palmitate uptake specificity."
    )
    active: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    defined: Stock = reads_amount(U)
    acids: Stock = reads_amount(U)
    laurate: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    traffic: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    escape = parameter(0.05 / T, nonnegative=True)
    glycolipid: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    relative = parameter(0.01, nonnegative=True)
    _hazard = turnover * active / (1 * U + mixed + defined + relative * glycolipid)
    deacylate = cycle(rate=_hazard * relative * glycolipid,
                      per_cycle=[move(1, glycolipid, lyso), form(1, acids)], publish_extent=True)
    salvage = cycle(rate=_hazard * mixed, per_cycle=[move(1, mixed, acids), form(1, base)],
                    publish_extent=True)
    release = cycle(rate=_hazard * defined, per_cycle=[move(1, defined, laurate), form(1, base)],
                    publish_extent=True)
    deliver = flow(source=base, target=available, rate=escape * base, publish_total=True)
    export = flow(source=laurate, target=bath, rate=route.traffic * traffic * laurate, publish_total=True)


active = cell.stock(lysosome, "mature_asah1", U)
c12 = cell.stock(lysosome, "ceramide_d18_1_c12_0", U)
acids = cell.stock(lysosome, "unresolved_ceramide_fatty_acids", U)
laurate = cell.stock(lysosome, "laurate", U)
base = cell.stock(lysosome, "sphingosine", U)
bath = cell.stock(cytosol, "outside_laurate", U)
psychosine = cell.stock(lysosome, "galactosylsphingosine", U)
# For the prior buffered delivery experiment, substitute this supply
# for l09_mitf_asah1.translation. The shared cell uses that translation.
buffered_supply = synthesis(
    active, 0.05 * U / T, source="Steady mature supply at assumed unit abundance.",
)
parts: tuple[Component, ...] = (
    Access(pool=galcer).named("lysosomal_galcer_access"),
    GalactosylBaseSalvage(enzyme=galc, substrate=psychosine, sugar=sugar, base=base),
    AcidCeramidase(active=active, mixed=lipid, defined=c12, acids=acids, laurate=laurate,
                   glycolipid=galcer, lyso=psychosine,
                   base=base, available=accessible, traffic=capacity, bath=bath),
    degradation(active, 0.05 / T, source="Match GALC illustrative lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, c12: 0 * U, acids: 0 * U,
                                laurate: 0 * U, base: 0 * U, bath: 0 * U, psychosine: 0 * U}
