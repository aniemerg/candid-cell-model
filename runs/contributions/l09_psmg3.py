"""A finite cytosolic assembly pulse supplies shared proteasome slots.

Q9BT73 IDA 651634 and IPI 651631 support proteasome and PAC4 contacts.
Human cryo-EM (doi:10.1038/s41467-024-52513-0) resolves PAC3/PAC4
on the alpha ring and dissociation during beta recruitment. Count each
ring kit as seven complementary subunits, separate from the added nuclear
germ-cell kits in l09_s20s. PAC1/PAC2 stay with each half until maturation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PairChaperones(Component):
    source = (
        "R-HSA-9908041, PMID 31067643. PAC3:PAC4 heterodimer stabilizes "
        "alpha4/5/6. Assume reversible pairing, 1/T at unit free partner, "
        "0.5/T dissociation to retain 0.5 U pairs at 0.5 U each free. "
        "Niu et al. PMID 35579278 EV2 Tab3 row 8597, ~89800 PAC3 copies "
        "per primary hepatocyte total. No active fraction or copy/U "
        "calibration, so leave abundances illustrative."
    )
    pac3: Stock = reads_amount(U)
    pac4: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * pac3 * pac4,
                 per_cycle=[spend(1, pac3), spend(1, pac4), form(1, pair)],
                 publish_extent=True)
    release = cycle(rate=dissociation * pair,
                    per_cycle=[spend(1, pair), form(1, pac3), form(1, pac4)])


class AlphaNucleation(Component):
    source = (
        "R-HSA-9908034, Satoh et al. PMID 31067643. Represent strongest "
        "PAC3:PAC4 contact PSMA5 explicitly. Unpack each supplied kit "
        "into one PSMA5 and one set of six other monomers at 2/T as "
        "input bookkeeping. Assume binding 2/T at unit partner and "
        "escape 0.2/T. Other six incorporated together downstream."
    )
    kit: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    psma5: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    seed: Stock = reads_amount(U)
    supply = parameter(2 / T, nonnegative=True)
    association = parameter(2 / (U * T), nonnegative=True)
    dissociation = parameter(0.2 / T, nonnegative=True)
    unpack = cycle(rate=supply * kit,
                   per_cycle=[spend(1, kit), form(1, psma5), form(1, remainder)])
    bind = cycle(rate=association * psma5 * pair,
                 per_cycle=[spend(1, psma5), spend(1, pair), form(1, seed)],
                 publish_extent=True)
    release = cycle(rate=dissociation * seed,
                    per_cycle=[spend(1, seed), form(1, psma5), form(1, pair)])


class RingBiogenesis(Component):
    source = (
        "Q9BT73 GO:0080129. Count assembled PAC3:PAC4, "
        "one pair per nascent alpha ring. Return it at beta recruitment "
        "and join two immature half-particles before maturation. "
        "Assume one T per stage at unit inputs. Ignore retirement "
        "of mature cores in this pulse."
    )
    chaperone: Stock = reads_amount(U)
    seed: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    # R-HSA-9908069, PMID 38600324. One POMP per alpha ring
    # before beta recruitment, retained in each half-particle.
    # Human cryo-EM PMID 39792683 supports destruction upon
    # maturation. Return PAC3:PAC4 but never recycle intact POMP.
    pomp: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    half: Stock = reads_amount(U)
    # R-HSA-9907919, PMIDs 38600324 and 18650933. Both POMP
    # and both PAC1:PAC2 pairs remain with the preholoproteasome.
    # R-HSA-9908101. Human endogenous intermediates (PMID
    # 39792683) support POMP degradation before PAC1:PAC2 release.
    # Pool intrinsic activation of catalytic sites within each core.
    # Split the former 1 T mean delay equally between activation,
    # POMP destruction and final release. No inter-core catalysis.
    activated: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    activation = parameter(3 / T, nonnegative=True)
    clearance = parameter(3 / T, nonnegative=True)
    preholo: Stock = reads_amount(U)
    maturation = parameter(3 / T, nonnegative=True)
    ready: Stock = reads_amount(U)
    # R-HSA-9907912, Q969U7 supports PAC1:PAC2 engagement of
    # alpha subunits. R-HSA-9908052 selects post-ring capture,
    # one pair per ring. PMID 39792683 supports release at maturation.
    support: Stock = reads_amount(U)
    supported: Stock = reads_amount(U)
    stabilization = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    build = cycle(
        rate=recruitment * seed * alpha,
        per_cycle=[spend(1, seed), spend(1, alpha), form(1, ring)],
    )
    stabilize = cycle(
        rate=stabilization * ring * support,
        per_cycle=[spend(1, ring), spend(1, support), form(1, supported)],
    )
    load_pomp = cycle(
        rate=capture * supported * pomp,
        per_cycle=[spend(1, supported), spend(1, pomp), form(1, licensed)],
    )
    # R-HSA-9907898. Select mammalian order in PMC11113775.
    # Use beta3 entry for PAC3:PAC4 release per human structural
    # model doi:10.1038/s41467-024-52513-0. b numbers denote ring
    # positions. Each includes its propeptide where applicable.
    # Unpack the optional kit as a bookkeeping step at 1/T, then
    # borrow the old encounter rate for each separate incorporation.
    b2: Stock = reads_amount(U)
    b3: Stock = reads_amount(U)
    b4: Stock = reads_amount(U)
    b5: Stock = reads_amount(U)
    b6: Stock = reads_amount(U)
    b1: Stock = reads_amount(U)
    b7: Stock = reads_amount(U)
    through_b2: Stock = reads_amount(U)
    through_b3: Stock = reads_amount(U)
    through_b4: Stock = reads_amount(U)
    through_b5: Stock = reads_amount(U)
    through_b6: Stock = reads_amount(U)
    through_b1: Stock = reads_amount(U)
    unpacking = parameter(1 / T, nonnegative=True)
    unpack = cycle(rate=unpacking * beta,
                   per_cycle=[spend(1, beta), form(1, b2), form(1, b3), form(1, b4), form(1, b5), form(1, b6), form(1, b1), form(1, b7)])
    load_b2 = cycle(
        rate=completion * licensed * b2,
        per_cycle=[spend(1, licensed), spend(1, b2), form(1, through_b2)],
    )
    load_b3 = cycle(
        rate=completion * through_b2 * b3,
        per_cycle=[spend(1, through_b2), spend(1, b3), form(1, through_b3), form(1, chaperone)],
    )
    load_b4 = cycle(
        rate=completion * through_b3 * b4,
        per_cycle=[spend(1, through_b3), spend(1, b4), form(1, through_b4)],
    )
    load_b5 = cycle(
        rate=completion * through_b4 * b5,
        per_cycle=[spend(1, through_b4), spend(1, b5), form(1, through_b5)],
    )
    load_b6 = cycle(
        rate=completion * through_b5 * b6,
        per_cycle=[spend(1, through_b5), spend(1, b6), form(1, through_b6)],
    )
    load_b1 = cycle(
        rate=completion * through_b6 * b1,
        per_cycle=[spend(1, through_b6), spend(1, b1), form(1, through_b1)],
    )
    load_b7 = cycle(
        rate=completion * through_b1 * b7,
        per_cycle=[spend(1, through_b1), spend(1, b7), form(1, half)],
    )
    join = cycle(
        rate=pairing * half * half,
        per_cycle=[spend(2, half), form(1, preholo)],
        publish_extent=True,
    )
    activate = cycle(rate=activation * preholo,
                     per_cycle=[spend(1, preholo), form(1, activated)])
    clear = cycle(rate=clearance * activated,
                  per_cycle=[spend(1, activated), form(1, cleared), form(2, fragments)])
    mature = cycle(
        rate=maturation * cleared,
        per_cycle=[spend(1, cleared), form(1, ready), form(2, support)],
        publish_extent=True,
    )


class CapAssembly(Component):
    source = (
        "R-HSA-9908019, PMID 31159305 HEK293T lid assembly. "
        "NCBI Gene 5714 identifies Rpn12 as PSMD8. Assume one "
        "LP2 plus Rpn12 gives one lid. Count one competent base "
        "set per lid and one 19S per newly available singly capped "
        "core. Borrow 1 T unit-input assembly times from the core. "
        "Assume permissive ATP binding without measuring hydrolysis."
    )
    lp2: Stock = reads_amount(U)
    rpn12: Stock = reads_amount(U)
    lid: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    # R-HSA-9908026, PMIDs 19490896 and 19781552. Human PSMD4
    # contacts PSMD1 and PSMD14. Assume a final stable association
    # after base and lid join, at the same 1/(U T) rate. The base
    # kit excludes PSMD4 and includes assembly factors implicitly.
    precursor: Stock = reads_amount(U)
    psmd4: Stock = reads_amount(U)
    # R-HSA-9907980. Assume PAAF1, PSMD10 and S5b return
    # on core engagement. PSMD2/Rpn1 stays in the mature base.
    s5b: Stock = reads_amount(U)
    p28: Stock = reads_amount(U)
    rpn14: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    finish = cycle(rate=assembly * lp2 * rpn12,
                   per_cycle=[spend(1, lp2), spend(1, rpn12), form(1, lid)])
    associate = cycle(rate=assembly * lid * base,
                      per_cycle=[spend(1, lid), spend(1, base), form(1, precursor)])
    stabilize = cycle(rate=assembly * precursor * psmd4,
                      per_cycle=[spend(1, precursor), spend(1, psmd4), form(1, cap)])
    engage = cycle(rate=assembly * cap * core,
                   per_cycle=[spend(1, cap), spend(1, core), form(1, slots),
                              form(1, s5b), form(1, p28), form(1, rpn14)], publish_extent=True)


psmd5 = cell.stock(cytosol, "free_psmd5", U)
psmd10 = cell.stock(cytosol, "free_psmd10", U)
paaf1 = cell.stock(cytosol, "free_paaf1", U)
precursor = cell.stock(cytosol, "lid_bound_19s_base_precursor", U)
psmd4 = cell.stock(cytosol, "unincorporated_psmd4", U)
lp2, rpn12, lid, base, cap, core = (
    cell.stock(cytosol, name, U) for name in (
        "proteasome_lp2", "free_psmd8", "complete_19s_lid", "competent_19s_base",
        "complete_19s_cap", "new_uncapped_20s_core",
    )
)
class OuterPair(PairChaperones):
    source = (
        "Borrow PAC3:PAC4 association 1/(U T) and escape 0.5/T "
        "for the reversible PSMG1:PSMG2 heterodimer."
    )


pac1 = cell.stock(cytosol, "free_psmg1", U)
pac2 = cell.stock(cytosol, "free_psmg2", U)
support = cell.stock(cytosol, "available_pac1_pac2", U)
pac3 = cell.stock(cytosol, "free_psmg3", U)
pac4 = cell.stock(cytosol, "free_psmg4", U)
available = cell.stock(cytosol, "available_pac3_pac4", U)
alpha = cell.stock(cytosol, "standard_alpha_ring_kits", U)
beta = cell.stock(cytosol, "standard_beta_ring_kits", U)
ring = cell.stock(cytosol, "pac3_bound_alpha_ring", U)
half = cell.stock(cytosol, "half_proteasomes", U)
psma5 = cell.stock(cytosol, "free_psma5", U)
remainder = cell.stock(cytosol, "alpha_kit_except_psma5", U)
seed = cell.stock(cytosol, "psmg3_psmg4_psma5", U)
pomp = cell.stock(cytosol, "available_pomp", U)
licensed = cell.stock(cytosol, "pomp_pac_alpha_ring", U)
fragments = cell.stock(cytosol, "pomp_peptide_equivalents", U)
activated = cell.stock(cytosol, "activated_core_with_pomp", U)
cleared = cell.stock(cytosol, "pomp_cleared_core_with_pac12", U)
preholo = cell.stock(cytosol, "standard_preholoproteasome", U)
supported = cell.stock(cytosol, "pac12_pac34_alpha_ring", U)
b2 = cell.stock(cytosol, "core_assembly_b2", U)
b3 = cell.stock(cytosol, "core_assembly_b3", U)
b4 = cell.stock(cytosol, "core_assembly_b4", U)
b5 = cell.stock(cytosol, "core_assembly_b5", U)
b6 = cell.stock(cytosol, "core_assembly_b6", U)
b1 = cell.stock(cytosol, "core_assembly_b1", U)
b7 = cell.stock(cytosol, "core_assembly_b7", U)
through_b2 = cell.stock(cytosol, "core_assembly_through_b2", U)
through_b3 = cell.stock(cytosol, "core_assembly_through_b3", U)
through_b4 = cell.stock(cytosol, "core_assembly_through_b4", U)
through_b5 = cell.stock(cytosol, "core_assembly_through_b5", U)
through_b6 = cell.stock(cytosol, "core_assembly_through_b6", U)
through_b1 = cell.stock(cytosol, "core_assembly_through_b1", U)
assembly = RingBiogenesis(b2=b2, b3=b3, b4=b4, b5=b5, b6=b6, b1=b1, b7=b7,
                          through_b2=through_b2, through_b3=through_b3, through_b4=through_b4, through_b5=through_b5, through_b6=through_b6, through_b1=through_b1,
                          activated=activated, cleared=cleared,
                          supported=supported, preholo=preholo, support=support, pomp=pomp, licensed=licensed, fragments=fragments,
                          chaperone=available, alpha=remainder, seed=seed, beta=beta, ring=ring, half=half, ready=core)
parts: tuple[Component, ...] = (
    OuterPair(pac3=pac1, pac4=pac2, pair=support),
    Access(pool=support).named("pac12_access"),
    Access(pool=pac1).named("free_pac1_access"),
    Access(pool=pac2).named("free_pac2_access"),
    CapAssembly(s5b=psmd5, p28=psmd10, rpn14=paaf1, precursor=precursor, psmd4=psmd4, lp2=lp2, rpn12=rpn12, lid=lid, base=base, cap=cap, core=core, slots=free),
    synthesis(pomp, 0.05 * U / T, source="Match one POMP per new PAC pair at basal supply."),
    degradation(pomp, 0.1 / T, source="Borrow 10 T free PAC lifetime, protect assembled POMP."),
    Access(pool=pomp).named("pomp_access"),
    AlphaNucleation(kit=alpha, remainder=remainder, psma5=psma5, pair=available, seed=seed),
    Access(pool=seed).named("pac_psma5_access"),
    Access(pool=psma5).named("free_psma5_access"),
    synthesis(psma5, 0 * U / T, source="Optional independent input beyond kit pulses."),
    degradation(psma5, 0.1 / T, source="Borrow free PAC3 lifetime for unbound subunit."),
    assembly, Access(pool=available).named("pac3_access"),
    PairChaperones(pac3=pac3, pac4=pac4, pair=available),
    Access(pool=pac3).named("free_pac3_access"),
    Access(pool=pac4).named("free_pac4_access"),
    *(synthesis(s, 0.05 * U / T, source="Replace free monomers at 0.5 U each.")
      for s in (pac1, pac2, pac3, pac4)),
    *(degradation(s, 0.1 / T, source="Assume 10 T free lifetime, bound forms protected.")
      for s in (pac3, pac4)),
)
# Add equal alpha and beta kits for a production pulse. One U per kit can yield
# 0.5 U cores, matched by finite cap inputs. Count new cores plus
# the increase in free and occupied slots when checking kit use.
start: dict[Stock, Quantity] = {
    **{s: 0 * U for s in (b2, b3, b4, b5, b6, b1, b7, through_b2, through_b3, through_b4, through_b5, through_b6, through_b1)},
    pac1: 0.5 * U, pac2: 0.5 * U, support: 0.5 * U,
    # For either PAC3:PAC4 subunit, free + available + seed + ring + supported + licensed + through_b2 changes only by turnover.
    psmd4: 0.5 * U, precursor: 0 * U,
    lp2: 0 * U, rpn12: 0.5 * U, base: 0 * U, lid: 0 * U, cap: 0 * U, core: 0 * U,
    activated: 0 * U, cleared: 0 * U,
    supported: 0 * U, preholo: 0 * U, pomp: 0.5 * U, licensed: 0 * U, fragments: 0 * U,
    psma5: 0 * U, remainder: 0 * U, seed: 0 * U,
    pac3: 0.5 * U, pac4: 0.5 * U,
    available: 0.5 * U, alpha: 0 * U, beta: 0 * U, ring: 0 * U, half: 0 * U,
}
