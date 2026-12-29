"""A delay between the CWC22 stage and first-step competence.

R03 CPX-26448 Description places B-act-I before catalytic priming.
Human cryo-EM (doi:10.1038/s41467-024-50785-0) resolves multiple intervening
states. Human catalytic activation structures (doi:10.1038/s41586-023-06049-w)
motivate PRP2 remodeling followed by Aquarius-dependent release of
the branch site. Model active AQR in its intron-binding complex
(O60306, PMID 25599396). Count one opportunity per exiting B-act-I marker. No extra RNA synthesis or processing. These are
stage equivalents, not estimates of completed splicing.

Use rapid nuclear exchange with the shared cytosolic ATP pool as for DDX46.
One ATP to ADP and phosphate per helicase step is a minimal effective debit,
omitting water and unsuccessful cycles. All rates are assumed. At unit
stocks remodeling and branching each take a mean 1 T, comparable to the
upstream marker delay. Balanced supply and loss retain active DHX16 near
one U with a tenfold longer renewal time. No physical time calibration.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, reads_amount, spend
from runs.contributions import l04_early_activation as early, l10_exchange as energy
from runs.contributions import l04_gpkow as gpkow
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CatalyticPriming(Component):
    source = "CPX-26448. Use the same rate as CWC22 recycling for stage entry."
    early_stage: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    dependent = parameter(0.5, within=(0, 1))
    waiting: Stock = reads_amount(U)
    # CPX-26450, PMID 39068178. One DHX16 and one AQR per B-act-II.
    # Pool the other resident proteins in the incoming stage equivalent.
    # Hold AQR until branch exposure. CPX-26458, PMID 39068178 retain
    # PRP2 and Aquarius in post-B-act. Assume both return upon branch
    # exposure. Include assembled, late, fourth and intermediate in
    # both enzyme totals. Only free enzymes turn over. Slower opening
    # then restricts free DHX16 for minor activation even after the
    # first ATP transfer. Compare free pools at fixed major input.
    # CPX-26451, PMID 39068178. One CDC40 (PRP17) joins the
    # PRP2-AQR particle. Buffer other incoming NTC partners. Assume
    # continuous occupancy to DHX15 disassembly. Count one CDC40 in each
    # stage from late through ILS, including the DHX8 complex. Compare
    # 0.1 and 1 U free CDC40 for B-act-II accumulation and SLU7 use.
    prp17: Stock = reads_amount(U)
    # CPX-26454, PMID 39068178. Resolve one SYF2 plus four PRPF19
    # subunits as one preassembled tetramer per B-act-IV. Assume
    # both stay through DHX15 disassembly (l04_ils). Count the
    # occupied cohort through the docked ILS in both totals.
    # At equal activated input lower DHX15 and follow late backlog.
    syf2: Stock = reads_amount(U)
    prp19: Stock = reads_amount(U)
    fourth: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    aquarius: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    prp2: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    relative = parameter(0.5, within=(0, 1))
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    # Assume a 0.5 T assembly delay at unit partners before ATP use.
    capture = parameter(2 / (U * U * T), nonnegative=True)
    remodeling = parameter(1 / (U * T), nonnegative=True)
    opening = parameter(1 / (U * T), nonnegative=True)
    branching = parameter(1 / T, nonnegative=True)
    enter = flow(
        source=external("post_b_act_i_opportunities"), target=waiting,
        rate=early.activation.return_rate * early_stage * (1 - dependent), publish_total=True,
    )
    require_coactivator = flow(
        source=external("post_b_act_i_opportunities"), target=pending,
        rate=early.activation.return_rate * early_stage * dependent, publish_total=True,
    )
    # PMID 25599396. IBC cross-links to U2 proteins in activated
    # particles. Model a composite docking surface including resident
    # SNRPA1, not an isolated binary contact or a second U2 debit.
    # Assume positioning precedes stable PRP2 capture. Split the
    # previous 0.5 T delay equally at unit inputs before retries.
    # Scarce DHX16 now traps one IBC in each positioned opportunity.
    positioned: Stock = reads_amount(U)
    encounter = parameter(4 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    position = cycle(rate=encounter * waiting * aquarius,
                     per_cycle=[spend(1, waiting), spend(1, aquarius), form(1, positioned)])
    detach = cycle(rate=escape * positioned,
                   per_cycle=[spend(1, positioned), form(1, waiting), form(1, aquarius)])
    assemble = cycle(rate=encounter * positioned * prp2,
                     per_cycle=[spend(1, positioned), spend(1, prp2), form(1, assembled)])
    recruitment = parameter(2 / (U * T), nonnegative=True)
    mature = cycle(rate=recruitment * assembled * prp17,
                   per_cycle=[spend(1, assembled), spend(1, prp17), form(1, late)])
    # Borrow B-act-II assembly timing at unit partner supplies.
    complete = cycle(rate=capture * late * syf2 * prp19,
                     per_cycle=[spend(1, late), spend(1, syf2), spend(1, prp19), form(1, fourth)])
    prime = cycle(
        rate=remodeling * fourth * atp * (cofactor + relative * modified) / (1 * U),
        per_cycle=[spend(1, fourth), spend(1, atp), form(1, adp), form(1, phosphate), form(1, intermediate)],
        publish_extent=True,
    )
    expose_branch = cycle(
        rate=opening * intermediate * atp,
        per_cycle=[spend(1, intermediate), form(1, prp2), form(1, aquarius), spend(1, atp), form(1, adp),
                   form(1, phosphate), form(1, competent)],
        publish_extent=True,
    )
    # Competent spliceosomes contain the catalytic machinery.
    first_step = flow(
        source=competent, target=external("first_step_events"),
        rate=branching * competent, publish_total=True,
    )


# One initial cohort each. Hepatocyte totals in PMID 35579278
# do not resolve engaged versus available SYF2.
syf2 = cell.stock(nucleus, "free_syf2", U)
tetramer = cell.stock(nucleus, "free_prpf19_tetramer", U)
fourth = cell.stock(nucleus, "major_bact_iv", U)
cdc40 = cell.stock(nucleus, "free_cdc40", U)
late = cell.stock(nucleus, "major_bact_iii_cdc40", U)
assembled = cell.stock(nucleus, "major_bact_ii_prp2_aqr", U)
aqr = cell.stock(nucleus, "active_aqr_ibc", U)
intermediate = cell.stock(nucleus, "post_prp2_bact", U)
dhx16 = cell.stock(nucleus, "active_dhx16", U)
pending = cell.stock(nucleus, "srrm1_dependent_opportunities", U)
waiting = cell.stock(nucleus, "late_b_act_opportunities", U)
competent = cell.stock(nucleus, "branching_competent", U)
positioned = cell.stock(nucleus, "major_bact_u2_positioned_ibc", U)
priming = CatalyticPriming(
    positioned=positioned,
    syf2=syf2, prp19=tetramer, fourth=fourth,
    prp17=cdc40, late=late, assembled=assembled, cofactor=gpkow.free, modified=gpkow.marked,
    early_stage=early.act_i, pending=pending, waiting=waiting, competent=competent, prp2=dhx16,
    intermediate=intermediate, aquarius=aqr, phosphate=phosphate_c,
    atp=energy.atp_c, adp=energy.adp_c,
)
parts: tuple[Component, ...] = (
    priming,
    Access(pool=positioned, ceiling=5 / T).named("u2_positioned_ibc_access"),
    Access(pool=aqr).named("aqr_ibc_access"),
    Access(pool=dhx16).named("dhx16_access"),
    degradation(aqr, 0.1 / T, source="Borrow active DHX16 lifetime of 10 T."),
    synthesis(dhx16, 0.1 * U / T, source="Assume effective DHX16 production and nuclear entry."),
    degradation(dhx16, 0.1 / T, source="Assume slow loss of active nuclear DHX16."),
)
start: dict[Stock, Quantity] = {cdc40: 1 * U, late: 0 * U, assembled: 0 * U, aqr: 1 * U, intermediate: 0 * U, dhx16: 1 * U, pending: 0 * U, waiting: 0 * U, competent: 0 * U}
start.update({positioned: 0 * U, syf2: 1 * U, tetramer: 1 * U, fourth: 0 * U})


