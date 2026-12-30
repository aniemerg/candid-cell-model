"""Optional two-helicase resolution of charged starts on licensed MAP1B.

PDB 8OZ0, PMID 38287194. One human EIF4A1 in eIF4F and another at the
entry site motivate this two-copy state. Assume it on the illustrative
eIF4E-eIF4G cohort only. The EIF4G3 cohort has its own loading route.
Release the entry copy on scanning and the cap copy on recognition.
Assume 1 ATP hydrolysis event(s) per scan with a linear dependence on
available ATP. Structure alone gives neither cost nor release timing.
Pool the other helicase cofactors as permissive in this branch.

PDB 7QP6, PMID 35732735, Reactome R-HSA-72669 and R-HSA-72697.
Hold one EIF1AX, eIF1, eIF3 and intact ternary complex per recruitment.
Hold one matched ribosome equivalent including its 60S until commitment.
An early exit restores all recruited inputs, leaving the cap complex
able to dissociate. At recognition, eIF5 is catalytic. Count one Met
toward the future chain and release its carrier early. The ternary GTP
supplies one phosphate and the GDP retained on eIF2. Hand the 40S with
EIF1AX and the matching 60S to l06_linear. Its eIF5B step owns joining,
the separate GTP cost, release of EIF1AX and transfer to elongation.

Call with_factor_starts(scenario) to split l06_abcf1 commitment capacity.
Both coefficients sum to the preselection value. Flux can change with
competition and waiting. Activation needs licensed messages and access
to loaded ternary material. Other MAP1B starts remain independent.
bl_charged_starts already allocates the loaded pool across all users.
Only new reversible states get local shares. The empty intermediates
and zero initial coefficient leave this route off unless selected.
All kinetic choices are illustrative. With unit partners use
1 per T for association at full reference drive and 0.5 per T for
escape. Borrow unit-input 1/T scanning and recognition from l06_linear.
"""
from cellmodel import (
    Component, Stock, T, U, cycle, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l05_cap as cap, l06_abcf1 as assisted, l06_linear as linear
from runs.contributions.l05_eif4a import active
from runs.contributions.l05_exchange import spent
from runs.contributions.l05_keops import modified
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.translation import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FactorStart(Component):
    source = __doc__
    template: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    eif1: Stock = reads_amount(U)
    eif1a: Stock = reads_amount(U)
    eif3: Stock = reads_amount(U)
    scanning: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    scanned: Stock = reads_amount(U)
    eif5: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)

    # Match the dimensions of AssistedLoading.commitment and replace one
    # reactant with a reference amount in the bimolecular cap encounter.
    resolved = parameter(0 / (U * U * T), nonnegative=True)
    reference = parameter(1 * U, nonnegative=True)
    recruit_rate = parameter(1 / (U * U * U * U * U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    scan_rate = parameter(1 / (U * T), nonnegative=True)
    recognition = parameter(1 / (U * T), nonnegative=True)
    cap_access = share(capped, capacity=ceiling * capped, grant=proportional)
    early_access = share(scanning, capacity=ceiling * scanning, grant=proportional)
    bind = cycle(
        rate=resolved * reference * template * helicase,
        per_cycle=[move(1, template, capped), spend(1, helicase)],
    )
    release = cycle(
        rate=escape * capped,
        per_cycle=[move(1, capped, template), form(1, helicase)],
    )
    recruit = cycle(
        rate=recruit_rate * capped * helicase * loaded * ribosome * eif1 * eif1a * eif3,
        per_cycle=[move(1, capped, scanning), spend(1, helicase), spend(1, loaded),
                   spend(1, ribosome), spend(1, eif1), spend(1, eif1a), spend(1, eif3)],
    )
    reject = cycle(
        rate=escape * scanning,
        per_cycle=[move(1, scanning, capped), form(1, helicase), form(1, loaded),
                   form(1, ribosome), form(1, eif1), form(1, eif1a), form(1, eif3)],
        publish_extent=True,
    )
    scan = cycle(
        rate=scan_rate * scanning * atp,
        per_cycle=[move(1, scanning, scanned), move(1, atp, adp), form(1, pi), form(1, helicase)],
        publish_extent=True,
    )
    commit = cycle(
        rate=recognition * scanned * eif5,
        per_cycle=[move(1, scanned, small), form(1, large), form(1, template),
                   form(1, helicase), form(1, eif1), form(1, eif3), form(1, discharged),
                   form(1, carrier), form(1, pi)],
        publish_extent=True,
    )


capped = cell.stock(cytosol, "map1b_charged_cap_helicase", U)
scanning = cell.stock(cytosol, "map1b_charged_dual_helicase_48s", U)
scanned = cell.stock(cytosol, "map1b_charged_scanned_48s", U)
route = FactorStart(
    template=cap.licensed, helicase=active, capped=capped, loaded=assisted.loaded,
    ribosome=free, eif1=linear.eif1, eif1a=linear.eif1a, eif3=linear.eif3,
    scanning=scanning, atp=atp_c, adp=adp_c, pi=phosphate_c, scanned=scanned,
    eif5=linear.eif5, discharged=spent, carrier=modified, small=linear.small, large=linear.spare,
).named("map1b_charged_factor_start")
parts = (route,)
start = {capped: 0 * U, scanning: 0 * U, scanned: 0 * U}


def with_factor_starts(scenario, *, strict=False):
    """Allocate a fraction or all of the existing charged MAP1B start coefficient."""
    portion = 1 if strict else 0.5
    direct, resolved = assisted.route.commitment, route.resolved
    total = (scenario.parameters.get(direct.key, direct.value)
             + scenario.parameters.get(resolved.key, resolved.value))
    return scenario.with_parameters(
        {direct: total * (1 - portion), resolved: total * portion},
        label="MAP1B charged starts with two EIF4A1 positions",
    )
