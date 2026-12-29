"""PRKAG2 builds an alpha2-beta2-gamma2 AMPK and its CBS sites hold AMP.

What is produced: Thr172-phosphorylated AMPK alpha2-beta2-gamma2, and a
second state of it with AMP bound at a gamma2 CBS site. What changes for
that state: it is no longer a substrate for the effective Thr172
phosphatase, so the phosphorylated cohort persists while AMP is held.

What another component sees:
  * PRKAG2 competes for the same finite free PRKAA2 and PRKAB2 chains that
    l12_ampk_assembly spends on alpha2-beta2-gamma1 and alpha2-beta2-gamma3,
    so adding gamma2 lowers l05_gamma1 latent trimer and, through it,
    l03_prkaa2_acc2 ACC2 inhibition and eEF2K marking.
  * Bound AMP leaves the free cytosolic AMP pool (l05_dtd1), which the
    l10_ampk brake and the l09_raptor energy checkpoint read as their
    activating signal. The AMP is held, not destroyed, and is returned on
    release, so adenylate is counted once.
  * Priming debits ATP to ADP (l10_exchange) and dephosphorylation returns
    the mark as free phosphate (l10_nak phosphate_c), so the phosphate is
    followed in both directions rather than appearing and vanishing.

Catalysis by this cohort is deliberately not assigned here: the GYS1 brake
already belongs to l10_ampk (alpha1-beta1-gamma2) and GYS2 to l10_gys2_ampk,
and a second phosphorylation of the same synthase would be a parallel
implementation of one mechanism. This module owns the gamma2 chain, the
trimer states and the Thr172 mark only.

Evidence, units and context (U is the model's unit amount; T its unit time):
  * PRKAG2 Q9UGJ0 and PRKAA2 P54646, UniProtKB 2026_04 Function. The four
    CBS domains of the gamma subunit bind AMP, ADP and ATP competitively;
    PRKAG2 carries the glycogen-linked gamma isoform (MEASURED binding,
    PMID 14722619, Scott et al. J Clin Invest 2004, purified human CBS
    modules, isothermal titration; site affinities in the low micromolar
    range at 37 C).
  * AMP bound at a CBS site inhibits Thr172 dephosphorylation by PP2C
    (MEASURED, PMID 7556205, Davies et al. FEBS Lett 1995, purified rat
    liver AMPK plus PP2C in vitro). Protection, not faster priming, is the
    step modeled here.
  * Allosteric activation is AMP-specific while both AMP and ADP protect
    the mark, and effects on LKB1 phosphorylation of Thr172 are small
    (MEASURED, PMID 23473038, Gowans et al. Cell Metab 2013, bacterially
    expressed human complexes). This module therefore applies no AMP boost
    to priming, departing from the ASSUMED twofold boost in l05_gamma1; the
    difference is deliberate and sits in the priming rate alone.
  * Glycogen, most strongly oligosaccharides carrying a single alpha-1,6
    branch, inhibits AMPK and suppresses Thr172 phosphorylation through the
    beta-subunit carbohydrate-binding module (MEASURED direction, PMID
    19187776, McBride et al. Cell Metab 2009, purified rat liver and
    recombinant complexes). PRKAB2 carries that module in this trimer, and
    the gate is read from the existing l10_glycogen extension residues; the
    mapping from residues to branch density is NOT resolved, so the half
    point is an ASSUMED, replaceable 1 U.
  * Abundance: primary human hepatocyte total 3.08e+04 copies/cell for
    PRKAA2 (PMID 35579278, Niu et al., EV2 Tab3 row 4687) is a whole-cell
    total; ploidy, the cytosolic active fraction and the share already
    committed to gamma1 and gamma3 trimers are unknown, not zero. No count
    for PRKAG2 is supplied. The free alpha2 and beta2 chains stay with
    their owner (l12_ampk_assembly); only the gamma2 cohort is declared
    here, as an ASSUMED 1 U steady state held by effective supply and loss
    standing in for PRKAG2 transcription, translation and chain exchange,
    which no Translation in this cell produces.
  * BORROWED rates: 1/(U^2 T) LKB1-STRAD-MO25 priming at unit ATP from
    l05_gamma1; 0.5/T unprotected Thr172 loss (2 T active lifetime) and the
    0.5 U adenine-nucleotide half point from l10_ampk; 1/(U T) encounter
    and 1/T release scales from the l11_relch tether.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l05_gamma1 import upstream
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_glycogen import glycogen
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_ampk_assembly import MuscleTrimer, alpha, beta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycogenGatedPriming(Component):
    """LKB1-STRAD-MO25 marks Thr172 of the assembled trimer, gated by glycogen.

    The kinase is retained: one ATP is spent per mark and leaves as ADP, so
    the phosphate enters the trimer rather than appearing from nothing. The
    gate is a rapid-equilibrium occupancy of the PRKAB2 carbohydrate-binding
    module by glycogen (PMID 19187776); with an empty glycogen pool it is 1
    and the step reduces to the l05_gamma1 priming rate.
    """
    source = __doc__
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    store: Stock = reads_amount(U)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    gate = parameter(1 * U, within=(0.001, 1000))
    prime = cycle(
        rate=priming * kinase * substrate * atp * gate / (gate + store),
        per_cycle=[move(1, substrate, marked), move(1, atp, adp)],
        publish_extent=True,
    )


class CbsOccupancy(Component):
    """AMP at a gamma2 CBS site protects the Thr172 mark; ATP displaces it.

    Binding moves one AMP out of the free cytosolic pool into the loaded
    state and release returns it, so total adenylate is unchanged and the
    AMP is counted once. Release rises with ATP occupancy of the same site
    (PMID 14722619); the ASSUMED residual fifth at zero ATP keeps AMP from
    being trapped and keeps no rate dividing by a pool that can empty.

    The dephosphorylation flow carries no phosphatase stock. Its effective
    0.5/T absorbs unassigned PPM1A, PP2A and PP2C activity on Thr172, which
    has no owner in this cell; when one is declared, this rate becomes
    enzyme-driven. Only the unloaded phosphorylated state is a substrate,
    which is the protection step itself (PMID 7556205). The mark leaves as
    free phosphate and the trimer returns intact to the unprimed pool.
    """
    source = __doc__
    marked: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    unprimed: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    liberated: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    affinity = parameter(0.5 * U, within=(0.001, 1000))
    decay = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=binding * marked * signal,
                 per_cycle=[move(1, marked, loaded), spend(1, signal)], publish_extent=True)
    unload = cycle(rate=release * loaded * (0.2 * affinity + atp) / (affinity + atp),
                   per_cycle=[move(1, loaded, marked), form(1, signal)], publish_extent=True)
    strip = cycle(rate=decay * marked,
                  per_cycle=[move(1, marked, unprimed), form(1, liberated)], publish_extent=True)


gamma = cell.stock(cytosol, "free_prkag2", U)
unprimed = cell.stock(cytosol, "unprimed_ampk_a2b2g2", U)
marked = cell.stock(cytosol, "thr172_ampk_a2b2g2", U)
loaded = cell.stock(cytosol, "amp_thr172_ampk_a2b2g2", U)

parts: tuple[Component, ...] = (
    MuscleTrimer(alpha=alpha, beta=beta, gamma=gamma, trimer=unprimed).named("l11_form_a2b2g2"),
    GlycogenGatedPriming(kinase=upstream, substrate=unprimed, marked=marked,
                         atp=atp_c, adp=adp_c, store=glycogen).named("l11_prkag2_priming"),
    CbsOccupancy(marked=marked, loaded=loaded, unprimed=unprimed, signal=amp,
                 atp=atp_c, liberated=phosphate_c).named("l11_prkag2_cbs"),
    Access(pool=gamma).named("l11_prkag2_access"),
    synthesis(gamma, 0.1 * U / T,
              source="Assumed effective PRKAG2 supply balancing 0.1/T loss at a 1 U free cohort."),
    degradation(gamma, 0.1 / T,
                source="Assumed 10 T free-chain lifetime, as for the l05_gamma1 upstream kinase. "
                       "Chains inside a trimer are protected and are not lost here."),
)
# Assumed starting cohort of free PRKAG2; all trimer states start empty so the
# assembly, priming and CBS loading are what fill them.
start: dict[Stock, Quantity] = {gamma: 1 * U, unprimed: 0 * U, marked: 0 * U, loaded: 0 * U}
