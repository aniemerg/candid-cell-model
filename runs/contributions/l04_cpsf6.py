"""Resolve a CFIm-enhanced step between exon joining and TREX-2 loading.

R03 Q16630 GO:0031124, GO:0046833 and mRNA binding IDA 449593.
Human processing assays (PMID 29276085) support enhanced recruitment
through CPSF6-containing CFIm. Purified human machinery (PMC8887125)
supports basal cleavage without CFIm. Keep the CPSF73-containing
nuclease separate from CFIm. Assume rapid reversible association
represented by a saturating recruitment term with half-effect at 1 U.
Assume both minor RNA cohorts are eligible, pooling 3' processing after
joining, before export. R-HSA-9970294 and PMID 29276085 motivate
a tandem PAS comparison. Assume the basal term uses a proximal site
and CFIm favors a distal site. Preserve the total hazard and pool
upstream products with the same methyl state for PAPOLA. Site choice
is recorded in distinct downstream fragments. Do not assume an effect
on protein identity or mRNA stability. XRN2 consumes exposed fragments
(Eaton et al. 2018), using the nuclear enzyme from ITS2 processing.

At unit enzyme and CFIm assume 2/T effective cleavage, matching previous
TREX-2 capture and leaving WMM able to compete for unmarked substrate.
Track one downstream RNA fragment per cleavage, with polyadenylation
resolved below. PMC2755688 mammalian reconstitution supports CPSF and
PABPN1-dependent processivity and about 250 residues. Assume a 10-A
primer followed by a 240-A processive extension (P51003 RHEA:11332).
Reserve CPSF activity implicitly during tailing. Free PABPN1 promotes
extension by rapid exchange with the pool used by PAXT. The tail
stays with the exported message. Rapid ATP and PPi exchange assumed. The factor cohort is closed over this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, flow, spend
from runs.contributions import l04_minor_activation as minor, l04_wmm as wmm
from runs.contributions import l04_paxt as paxt, l05_dtd1 as products, l10_exchange as energy
from runs.contributions.l04_nol9 import xrn2
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class EndProcessing(Component):
    source = "Q16630. Assume a common low-substrate regime for both 3' processing reactions."
    enzyme: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    proximal: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    basal = parameter(1 / (U * T), nonnegative=True)
    extra = parameter(2 / (U * T), nonnegative=True)
    short = cycle(
        rate=basal * enzyme * precursor,
        per_cycle=[spend(1, precursor), form(1, ready), form(1, proximal)], publish_extent=True,
    )
    cleave = cycle(
        rate=extra * factor / (factor + 1 * U) * enzyme * precursor,
        per_cycle=[spend(1, precursor), form(1, ready), form(1, fragment)], publish_extent=True,
    )


cfim = cell.stock(nucleus, "cpsf6_cfim", U)
complete = cell.stock(nucleus, "assembled_cpsf", U)
enzyme = cell.stock(nucleus, "active_cpsf73_machinery", U)
plain_ready = cell.stock(nucleus, "minor_plain_export_ready", U)
marked_ready = cell.stock(nucleus, "minor_m6a_export_ready", U)
proximal = cell.stock(nucleus, "minor_proximal_downstream_fragments", U)
fragment = cell.stock(nucleus, "minor_downstream_fragments", U)
plain_cut = cell.stock(nucleus, "minor_plain_cleaved", U)
marked_cut = cell.stock(nucleus, "minor_m6a_cleaved", U)
plain = EndProcessing(
    enzyme=complete, factor=cfim, precursor=minor.joined, ready=plain_cut, fragment=fragment, proximal=proximal,
).named("plain_end_processing")
marked = EndProcessing(
    enzyme=complete, factor=cfim, precursor=wmm.tagged, ready=marked_cut, fragment=fragment, proximal=proximal,
).named("marked_end_processing")
parts: tuple[Component, ...] = (
    plain, marked, Access(pool=wmm.tagged).named("marked_pas_access"),
    synthesis(enzyme, 0.1 * U / T, source="Assumed delivery and assembly of competent nuclease."),
    degradation(enzyme, 0.1 / T, source="Assumed lifetime tenfold longer than basal processing."),
)
start: dict[Stock, Quantity] = {
    cfim: 1 * U, enzyme: 1 * U, plain_ready: 0 * U, marked_ready: 0 * U, fragment: 0 * U,
}


class NuclearPolyadenylation(Component):
    source = (
        "P51003. Each adenylate costs one ATP and releases one PPi. "
        "Assume 1 T per stage at unit partners, including buffered CPSF, "
        "with 1 U PABPN1 for half maximal extension. Effective rates "
        "absorb repeated additions. A small RNA pulse can exhaust ATP."
    )
    enzyme: Stock = reads_amount(U)
    cut: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    binder: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    initiation = parameter(1 / (U * U * T), nonnegative=True)
    extension = parameter(2 / (U * U * T), nonnegative=True)
    prime = cycle(
        rate=initiation * enzyme * cut * atp,
        per_cycle=[spend(1, cut), spend(10, atp), form(1, primed), form(10, ppi)],
    )
    extend = cycle(
        rate=extension * enzyme * primed * atp * binder / (1 * U + binder),
        per_cycle=[spend(1, primed), spend(240, atp), form(1, ready), form(240, ppi)],
        publish_extent=True,
    )


papola = cell.stock(nucleus, "active_papola", U)
plain_primer = cell.stock(nucleus, "minor_plain_a10", U)
marked_primer = cell.stock(nucleus, "minor_m6a_a10", U)
parts += (
    synthesis(papola, 0.1 * U / T, source="Assume unit nuclear PAP alpha steady supply."),
    degradation(papola, 0.1 / T, source="Borrow 10 T CPSF73 lifetime."),
    *(NuclearPolyadenylation(enzyme=papola, cut=cut, primed=primer, ready=ready,
                            binder=paxt.pabpn1, atp=energy.atp_c, ppi=products.ppi).named(name)
      for name, cut, primer, ready in (
          ("plain_papola", plain_cut, plain_primer, plain_ready),
          ("marked_papola", marked_cut, marked_primer, marked_ready),
      )),
)
start.update({papola: 1 * U, plain_cut: 0 * U, marked_cut: 0 * U,
              plain_primer: 0 * U, marked_primer: 0 * U})


class FragmentDisposal(Component):
    source = (
        "Assume 1 T per fragment at unit XRN2 and low load as for ITS2. "
        "Assume equal affinities and half saturation at 1 U total. "
        "One clearance equivalent per downstream fragment, bases implicit."
    )
    enzyme: Stock = reads_amount(U)
    short_utr: Stock = reads_amount(U)
    long_utr: Stock = reads_amount(U)
    digested: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    _hazard = activity * enzyme / (1 * U + short_utr + long_utr)
    proximal_exit = flow(source=short_utr, target=digested, rate=_hazard * short_utr, publish_total=True)
    distal_exit = flow(source=long_utr, target=digested, rate=_hazard * long_utr, publish_total=True)


digested = cell.stock(nucleus, "minor_downstream_digested", U)
parts += (FragmentDisposal(enzyme=xrn2, short_utr=proximal, long_utr=fragment, digested=digested),)
start.update({proximal: 0 * U, digested: 0 * U})


class CPSFAssembly(Component):
    source = (
        "R-HSA-9770560, PMID 25301781. Pair a recognition module "
        "(CPSF1, CPSF4, FIP1L1, WDR33) with a Zn-loaded CPSF3:CPSF2 "
        "cleavage unit. Assume one complement of each, symplekin "
        "permissive. Borrow 1 T association at unit partners and 2 T "
        "residence as for CF II. Hepatocyte subunit half-lives in hours "
        "(PMID 29449567) do not specify complex lifetime in model T."
    )
    cleavage: Stock = reads_amount(U)
    recognition: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(
        rate=binding * cleavage * recognition,
        per_cycle=[spend(1, cleavage), spend(1, recognition), form(1, assembled)],
        publish_extent=True,
    )
    dissociate = cycle(
        rate=release * assembled,
        per_cycle=[spend(1, assembled), form(1, cleavage), form(1, recognition)],
    )


# Only free cleavage units turn over. Histone U7 still uses this pool.
# Count complete plus H1-0 and FOS-bound CPSF in both module balances.
recognition = cell.stock(nucleus, "cpsf1_cpsf4_fip1l1_wdr33", U)
parts += (
    CPSFAssembly(cleavage=enzyme, recognition=recognition, assembled=complete),
    Access(pool=complete).named("complete_cpsf_access"),
)
start.update({recognition: 1 * U, complete: 0 * U})
