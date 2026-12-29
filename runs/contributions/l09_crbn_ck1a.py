"""Wnt lets CRBN destroy CK1 alpha, so beta-catenin keeps its unprimed state.

Q96SW2, PMID 34489457 (Shi et al. 2021, Nat Commun; cultured cells with
zebrafish and Drosophila phenotypes): CRBN is a positive regulator of Wnt
signalling and a component of the beta-catenin destruction complex, Wnt
stimulation induces the CRBN interaction with CK1 alpha and its
ubiquitination without any immunomodulatory drug, the destruction complex
keeps CK1 alpha stable when Wnt is absent and recruits CRBN to target it for
degradation when Wnt arrives. The GO row gives positive regulation of the Wnt
pathway for CRBN from that study.

l12_apc_axin primes Ser45 of captured beta-catenin with a cytosolic CK1 alpha
pool that had only a first-order loss, and GSK3 then completes the four-site
degron that beta-TrCP tags. l09_crbn keeps a nuclear CRBN for MEIS2. Add a
cytosolic CRBN cohort that, in proportion to the Wnt-engaged LRP6 signalosome
of l06_cdk14, moves one ubiquitin package of l09_fem1a onto CK1 alpha and
sends it to the proteasome of l09_turnover.

So Wnt now lowers the priming kinase, fewer captured beta-catenin units reach
the degron, and more stays for the TCF and LEF routes, while the proteasome
and the ubiquitin packages gain one more client. The signalosome starts at
zero, so only the slow basal branch runs by default.

Compare the four-site degron and retired beta-catenin across Wnt inputs at
equal APC sites. The nuclear CRBN of l09_crbn is a separate cohort, as the
compartments differ. That the destruction complex itself must recruit CRBN is
not resolved: only the Wnt dependence is modeled. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_cdk14 import retained as signalosome
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l12_apc_axin import ck1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WntGatedTagging(Component):
    source = (
        "PMID 34489457 for the ligase, the substrate, the Wnt dependence and "
        "the proteasomal fate. No rate, site or chain length is reported. "
        "Borrow the generic 1/(U² T) transfer of l09_spop with one precharged "
        "package for the chain, a basal tenth of that without Wnt, and a half "
        "response at 0.1 U engaged signalosome, an assumed scale since the "
        "receptor states start empty. CRBN is read and retained; the CRL4 "
        "scaffold and DDB1 that l09_crbn resolves in the nucleus are lumped "
        "into this cohort, so one unit means one competent ligase."
    )
    ligase: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    basal = parameter(0.1, nonnegative=True)
    half = parameter(0.1 * U, within=(0.001, 1000))
    tag = cycle(
        rate=transfer * ligase * client * donor * (basal + signal / (half + signal)),
        per_cycle=[spend(1, client), spend(1, donor), form(1, tagged)],
        publish_extent=True,
    )


crbn, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "cytosolic_available_crbn", "tagged_ck1_alpha", "proteasome_ck1_alpha",
        "ck1_alpha_peptide_equivalents",
    )
)
# CK1 alpha, the signalosome, the packages and the proteasome keep their
# declarations, starting amounts and policies with their owners.
parts: tuple[Component, ...] = (
    WntGatedTagging(ligase=crbn, signal=signalosome, client=ck1, donor=donor,
                    tagged=tagged).named("l09_crbn_tags_ck1_alpha"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("l09_deliver_ck1_alpha"),
    Process(bound=busy, free=free, products=products).named("l09_process_ck1_alpha"),
    Access(pool=crbn).named("l09_cytosolic_crbn_access"),
    Access(pool=tagged).named("l09_tagged_ck1_alpha_access"),
    synthesis(crbn, 0.01 * U / T, source="Assume supply holding 0.1 U competent cytosolic ligase."),
    degradation(crbn, 0.1 / T, source="Borrow the 10 T ligase lifetime used across this cell."),
)
# Each tagged or proteasome-bound unit counts one CK1 alpha with its package.
start: dict[Stock, Quantity] = {crbn: 0.1 * U, tagged: 0 * U, busy: 0 * U, products: 0 * U}
