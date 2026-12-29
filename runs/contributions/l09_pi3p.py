"""Resolve the lipid signal previously implicit in ULK-dependent loading.

R03 CPX-26575 (inferred), RHEA:12709. Human initiation supercomplex
structure doi:10.1038/s41594-025-01557-x supports physical recruitment.
Assume priming precedes stable association in this cohort. Count one
ULK complex per recruited ATG14–Beclin–VPS34 patch as an effective unit,
without assigning a unique oligomeric state.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l09_ulk as u, l09_turnover as p
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceExchange(Component):
    source = (
        "R-HSA-5679239 and PMID 24013547, mammalian live imaging of "
        "ULK association with ER omegasomes. Restrict to ER-derived "
        "patches. Assume excess membrane, effective 1 T targeting "
        "matching unit-input priming and 2 T unbound residence. "
        "Only soluble complex remains available for NEDD4L."
    )
    soluble: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    arrival = parameter(1 / T, nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    target_er = flow(source=soluble, target=surface, rate=arrival * soluble)
    return_free = flow(source=surface, target=soluble, rate=departure * surface)


class BeclinExchange(SurfaceExchange):
    source = (
        "R-HSA-5679266, PMID 20713597. ATG14-dependent ER targeting "
        "of the Beclin complex. Assume prior priming, a competent "
        "ATG14 subunit and reversible membrane residence until ULK "
        "capture. Borrow ULK targeting 1/T and return 0.5/T without "
        "inferring identical targeting factors."
    )


class Patch(Component):
    source = (
        "CPX-26575 GO:0052742. Active recruited VPS34 makes PI3P from "
        "local PI and ATP repeatedly until cargo loading. Assume one "
        "PI3P equivalent moves into each loaded membrane. Recycle the "
        "scaffold and dephosphorylated site then, with phosphatase implicit. "
        "Assume mass action at low occupancy, 1 U/T at unit reactants."
    )
    scaffold: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    enhanced: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    pi3p: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    clustered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    recruit = cycle(
        rate=association * scaffold * primed,
        per_cycle=[spend(1, scaffold), spend(1, primed), form(1, recruited)],
    )
    # O75385, PMID 27938392. ATG14 Ser29 phosphorylation increases
    # VPS34 activity in mammalian models. Assume one resident active
    # ULK1 per patch acts in cis, 1 T at unit ATP. Assume twofold
    # enhancement and excess phosphatase with 2 T mean persistence.
    marking = parameter(1 / (U * T), nonnegative=True)
    gain = parameter(2, nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    modify = cycle(rate=marking * recruited * atp,
                   per_cycle=[spend(1, recruited), spend(1, atp), form(1, enhanced), form(1, adp)])
    relax = cycle(rate=reset * enhanced,
                  per_cycle=[spend(1, enhanced), form(1, recruited), form(1, phosphate)])
    phosphorylate = cycle(
        rate=activity * (recruited + gain * enhanced) * pi * atp,
        per_cycle=[spend(1, pi), spend(1, atp), form(1, pi3p), form(1, adp)],
        publish_extent=True,
    )
    load = cycle(
        rate=loading * recruited * pi3p * client,
        per_cycle=[spend(1, recruited), spend(1, pi3p), spend(1, client),
                   form(1, scaffold), form(1, site), form(1, phosphate), form(1, clustered)],
        publish_extent=True,
    )


    # Both Beclin and ATG14 phosphates return on stimulated patch turnover.
    load_enhanced = cycle(
        rate=loading * enhanced * pi3p * client,
        per_cycle=[spend(1, enhanced), spend(1, pi3p), spend(1, client),
                   form(1, scaffold), form(1, site), form(2, phosphate), form(1, clustered)],
    )


enhanced = cell.stock(cytosol, "ulk1_bound_p_atg14_pi3kc3_c1", U)
# Cytosolic leaflet, with no entry into the ER lumen. Include both
# surface and both recruited states in the ULK balance. Priming phosphate
# returns on patch recycling, independently of lipid incorporation.
er_beclin = cell.stock(cytosol, "er_face_primed_beclin_pi3kc3_c1", U)
surface = cell.stock(cytosol, "er_face_active_ulk1_complex", U)
recruited = cell.stock(cytosol, "scaffold_bound_pi3kc3_c1", U)
pi = cell.stock(cytosol, "initiation_patch_pi", U)
pi3p = cell.stock(cytosol, "initiation_patch_pi3p", U)
# Before closure each waiting or WIPI-bound patch carries its PI3P
# and client together. l09_wipi2 moves the lipid to incorporated.
waiting = cell.stock(cytosol, "pi3p_loaded_cargo_patch", U)
incorporated = cell.stock(cytosol, "loaded_membrane_pi3p", U)
patch = Patch(enhanced=enhanced, scaffold=surface, phosphate=phosphate_c, primed=er_beclin, recruited=recruited, site=u.site,
              pi=pi, pi3p=pi3p, client=u.client, clustered=waiting,
              atp=atp_c, adp=adp_c)
# Only free scaffold enters the NEDD4L route. The finite preassembled site
# cohort has no replenishment during the pulse. PI + PI3P + loaded patches + incorporated
# stays fixed when comparing association rates at equal initial lipid.
parts: tuple[Component, ...] = (
    BeclinExchange(soluble=u.primed, surface=er_beclin),
    p.Access(pool=er_beclin).named("er_primed_beclin_access"),
    p.Access(pool=recruited).named("basal_atg14_access"),
    p.Access(pool=enhanced).named("phospho_atg14_access"),
    p.Access(pool=u.client).named("bulk_autophagy_client_access"),
    p.Access(pool=u.kinase).named("ulk_access"),
    p.Access(pool=surface).named("er_ulk_access"),
    SurfaceExchange(soluble=u.kinase, surface=surface), patch,
)
start: dict[Stock, Quantity] = {er_beclin: 0 * U, enhanced: 0 * U, waiting: 0 * U, surface: 0 * U, recruited: 0 * U, pi: 0 * U, pi3p: 0 * U, incorporated: 0 * U}
