"""Replication-dependent H2A cohort, separate from the H4 pulse.

R-HSA-77584 and PMID 10207079 (mouse H2a-614 substrate, human SLBP)
motivate an SLBP-facilitated U7 route. Also allow
residual processing without SLBP. R-HSA-77585 and PMID 16714279
(human ZFP100 binding to Lsm11 and histone reporter processing)
support bridging U7 to the occupied stem-loop. Lump ZFP100 association
with U7 into recruitment. Each recruited particle temporarily leaves
the pool available for H4 cleavage and returns intact with ZFP100.
R-HSA-159046/159050 motivate one TAP pair per cargo
with ALY and cap exchange buffered. Short pulse with closed SLBP pool.
Assume rapid nuclear return after message inactivation. An H2A input
can delay CBC cargo delivery and compete for ribosomes. Count one SLBP
in each bound precursor, recruited, mature, loaded, docked and translatable message.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_histone_core as hcc, l04_nxf1 as tap, l12_lsm11 as u7
from runs.contributions.l08_nup98 import resident, primed
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class H2AProcessing(Component):
    source = (
        "Assume 1 T encounter at unit SLBP and stable stem-loop binding. "
        "Borrow TAP capture and transit from TapLoading and 4 T message life from H4."
    )
    factor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    direct: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    # R-HSA-111438, PMID 11782445. Track the ZFP100-associated U7
    # fraction without requiring a bridge contact to SLBP. PMID 10207079
    # reports residual 5-10% processing in mouse H2a-614 extract assays.
    # Assume a slower encounter for a compatible human H2A cohort,
    # not a kinetic fit to that endpoint. Allow later stem-loop capture
    # before export. Compare low and unit SLBP at fixed precursor pulse,
    # counting direct in both U7 and bridge totals, bare in cleaved RNA.
    # Proportional access up to two unit encounters per T.
    direct_rate = parameter(0.1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    precursors = share(precursor, capacity=ceiling * precursor, grant=proportional)
    particles = share(particle, capacity=ceiling * particle, grant=proportional)
    bridges = share(bridge, capacity=ceiling * bridge, grant=proportional)
    factors = share(factor, capacity=ceiling * factor, grant=proportional)
    additional: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    direct_engaged: Stock = reads_amount(U)
    choices = share(recruited, capacity=ceiling * recruited, grant=proportional)
    mature: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    # Assume one T for recruitment at unit partners, then the H4 rate
    # at unit U7 since each recruited complex already carries one U7.
    docking = parameter(1 / (U * U * T), nonnegative=True)
    # Q9UKF6, PMID 32029631. Count one active CPSF73 cleavage module
    # on each engaged U7 complex, with or without SLBP. Include both
    # states in U7, ZFP100, H2A and enzyme totals but only engaged in
    # SLBP. Split the 1 T unit-pool delay equally. At fixed U7 compare
    # 0.1 and 1 U H2A for competing H4 and nuclear CPSF assembly.
    recruitment = parameter(2 / (U * T), nonnegative=True)
    cleavage = parameter(2 / T, nonnegative=True)
    # PMID 30507380 proposes S-phase histone pre-mRNA cleavage by
    # MBLAC1. Human U7 structures (PMID 32029631) support CPSF73.
    # Optional effective contribution on the same presented H2A RNA,
    # without inferring stable U7 membership or a second cleavage.
    # Borrow the CPSF73 per-unit rate, buffering metal and water.
    alternate = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    # R-HSA-77587. Model only the SLBP-positive subset. TAP-dependent
    # pore docking need not require SLBP on other histone templates.
    # Use resident plus primed NUP98 as a pore capacity signal like
    # l04_nxf1. Split the former 1 T transit equally at 1 U pores.
    # Compare 0.1 vs 1 U resident at matched H2A input. Include docked
    # in both TAP and SLBP totals before release into translation.
    npc_capture = parameter(2 / (U * T), nonnegative=True)
    transit = parameter(2 / T, nonnegative=True)
    loss = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=association * factor * precursor,
                 per_cycle=[spend(1, factor), spend(1, precursor), form(1, bound)])
    recruit = cycle(
        rate=docking * particle * bridge * bound,
        per_cycle=[spend(1, particle), spend(1, bridge), spend(1, bound), form(1, recruited)],
        publish_extent=True,
    )
    pair = cycle(
        rate=direct_rate * particle * bridge * precursor,
        per_cycle=[spend(1, particle), spend(1, bridge), spend(1, precursor), form(1, direct)],
        publish_extent=True,
    )
    bind_direct = cycle(rate=recruitment * nuclease * direct,
                        per_cycle=[spend(1, nuclease), spend(1, direct), form(1, direct_engaged)])
    bind_recruited = cycle(rate=recruitment * nuclease * recruited,
                           per_cycle=[spend(1, nuclease), spend(1, recruited), form(1, engaged)])
    cut = cycle(
        rate=cleavage * direct_engaged,
        per_cycle=[spend(1, direct_engaged), form(1, nuclease), form(1, bare), form(1, fragment),
                   form(1, particle), form(1, bridge)],
    )
    recover = cycle(rate=association * bare * factor,
                    per_cycle=[spend(1, bare), spend(1, factor), form(1, mature)])
    process = cycle(
        rate=cleavage * engaged,
        per_cycle=[spend(1, engaged), form(1, nuclease), form(1, mature), form(1, fragment),
                   form(1, particle), form(1, bridge)], publish_extent=True,
    )
    alternate_cut = cycle(
        rate=alternate * additional * recruited,
        per_cycle=[spend(1, recruited), form(1, mature), form(1, fragment),
                   form(1, particle), form(1, bridge)],
    )
    load = cycle(rate=capture * mature * receptor,
                 per_cycle=[spend(1, mature), spend(1, receptor), form(1, loaded)])
    dock = flow(source=loaded, target=docked, rate=npc_capture * loaded * (resident + primed),
                publish_total=True)
    export = cycle(rate=transit * docked,
                   per_cycle=[spend(1, docked), form(1, receptor), form(1, template)],
                   publish_extent=True)
    silence = cycle(rate=loss * template,
                    per_cycle=[spend(1, template), form(1, inactive), form(1, factor)])


mblac1 = cell.stock(nucleus, "active_mblac1", U)
bridge = cell.stock(nucleus, "free_znf473", U)
recruited = cell.stock(nucleus, "u7_znf473_slbp_h2a", U)
complexed = cell.stock(nucleus, "cpsf73_u7_slbp_h2a", U)
direct_engaged = cell.stock(nucleus, "cpsf73_u7_h2a", U)
direct = cell.stock(nucleus, "u7_znf473_h2a_without_slbp", U)
bare = cell.stock(nucleus, "cleaved_h2a_without_slbp", U)
slbp = cell.stock(nucleus, "free_slbp", U)
precursor = cell.stock(nucleus, "canonical_h2a_pre_mrna", U)
bound = cell.stock(nucleus, "slbp_h2a_pre_mrna", U)
mature = cell.stock(nucleus, "slbp_h2a_mature", U)
fragment = cell.stock(nucleus, "h2a_downstream_fragment", U)
loaded = cell.stock(nucleus, "tap_slbp_h2a", U)
docked = cell.stock(nucleus, "npc_tap_slbp_h2a", U)
template = cell.stock(cytosol, "slbp_h2a_message", U)
inactive = cell.stock(cytosol, "h2a_inactive_message", U)
engaged = cell.stock(cytosol, "canonical_h2a_ribosomes", U)
protein = cell.stock(cytosol, "new_soluble_canonical_h2a", U)
# MBLAC1 forms a 2-chain enzyme. Mature MBLAC1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
mblac1_assembly = homomer(
    "MBLAC1", nucleus, mblac1, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB A4D2B0 (MBLAC1), RHEA:68096. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    H2AProcessing(factor=slbp, precursor=precursor, bound=bound, particle=u7.particle,
                  bridge=bridge, recruited=recruited, direct=direct, bare=bare,
                  engaged=complexed, direct_engaged=direct_engaged,
                  additional=mblac1, nuclease=hcc.active, mature=mature, fragment=fragment, receptor=tap.pair,
                  resident=resident, primed=primed, docked=docked,
                  loaded=loaded, template=template, inactive=inactive),
    tr.Translation(message=template, free=tr.free, engaged=engaged,
                   product=protein).named("translate_canonical_h2a"),
    synthesis(mblac1_assembly.chain, 0 * U / T, source="Optional nuclear pulse during S phase only."),
    degradation(mblac1, 0.1 / T, source="Borrow 10 T active CPSF73 lifetime."),
    degradation(protein, 0.1 / T, source="Borrow soluble H4 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {
    complexed: 0 * U, direct_engaged: 0 * U,
    direct: 0 * U, bare: 0 * U,
    mblac1: 0 * U, bridge: 1 * U, recruited: 0 * U,
    slbp: 1 * U, precursor: 0 * U, bound: 0 * U, mature: 0 * U, fragment: 0 * U,
    loaded: 0 * U, docked: 0 * U, template: 0 * U, inactive: 0 * U, engaged: 0 * U, protein: 0 * U,
}
parts = (*parts, *mblac1_assembly.parts)
start.update(mblac1_assembly.start)
