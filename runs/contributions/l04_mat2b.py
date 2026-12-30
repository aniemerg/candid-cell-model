"""R-HSA-5603114. Transfer the 2:1 human MAT2A:MAT2B complex
to the existing nuclear MAT2A cohort with rapid solute exchange.
doi:10.1021/acs.biochem.1c00672 reports two active sites per
dimer, ~4 nM binding and stabilization in purified assays.
Prefer that matched kinetic comparison over an assumed change
in SAM sensitivity. Retain activity per site and protect bound
sites from free loss. No conversion of nM to model units.

Compare at fixed initial MAT2A and varying MAT2B pulse. Track
free sites plus twice complex against import and free loss.
Each SAM made uses one methionine and ATP, releasing Pi and PPi.
K and Mg buffered. Follow competition for methionine with MARS1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l10_mat2a as m
from runs.nuclear_inventory import cell, nucleus


class MatStabilization(Component):
    source = "Assume unit encounter per preassembled dimer and 10 T residence. Conserve regulator."
    sites: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    join = cycle(rate=on * (sites / 2) * beta,
                 per_cycle=[spend(2, sites), spend(1, beta), form(1, bound)])
    leave = cycle(rate=off * bound,
                  per_cycle=[spend(1, bound), form(2, sites), form(1, beta)])


beta = cell.stock(nucleus, "available_mat2b", U)
bound = cell.stock(nucleus, "mat2a_dimer_mat2b", U)
parts: tuple[Component, ...] = (
    m.Access(pool=m.active).named("mat2a_free_access"),
    MatStabilization(sites=m.active, beta=beta, bound=bound),
    m.NuclearMethionineActivation(sites=bound, met=m.met, atp=m.atp_c, sam=m.sam,
                                  pi=m.phosphate_c, ppi=m.ppi, turnover=2 / T).named("mat2ab_output"),
)
start: dict[Stock, Quantity] = {beta: 0 * U, bound: 0 * U}


# Methyl donor metabolism, translation of human MAT2B.
# Reviewed UniProtKB 2026_04 Q9NZL9, GO:0005634 nucleus (IDA). One human MAT2B regulatory
# chain can bind a MAT2A dimer containing two catalytic sites (PMIDs 10644686 and 23189196).
# Human biochemical measurements support stabilization (DOI 10.1021/acs.biochem.1c00672).
# Consider one available regulatory chain per newly made chain. MAT2B does not itself catalyze
# SAM production. Keep the same per-site activity in both free and stabilized MAT2A dimers.
# One delivered nuclear regulator can stabilize one MAT2A dimer. Its two protected sites can
# continue to make SAM at the original activity per site. Assume bound regulator escapes free
# loss until dissociation. No extra catalytic site is created. This changes the SAM supply
# available to H3K27 writers in shared_cell.donor_limited().
# Human Protein Atlas hepatocytes, ENSG00000038274 at 74 nCPM. Assume one U of mature message
# per million normalized counts across the transcriptome. This is a relative scenario weight.
# It does not determine a protein concentration, isoform or steady replacement rate. Keep the
# initial protein stocks unchanged.
# RefSeq Select NM_013283.5 matches the reviewed length of 334 residues. Borrow 10 residues/s
# from human translation reporters (Morisaki et al., PMID 27313040). Assume 600 s/T. Each
# completed chain frees one shared ribosome. Start with mature message.
# Assume a single effective maturation and nuclear entry wait. Total mean transit time is 1 T.
# Carrier and energy demands and transit losses are omitted.

from runs.processing_clients import translated_product as donor_translation
from runs.expression_sources import Delivery as DonorDelivery
from runs.expression_inventory import cytosol as donor_cytosol
from runs.contributions.l09_turnover import Access as DonorAccess
from runs.protein_turnover import degradation as donor_loss


parts += (
    DonorAccess(pool=beta).named("mat2b_donors_free_access"),
    donor_loss(beta, 0.05 / T, source="Assumed loss of the unbound nuclear regulator."),
)

donor_precursor = cell.stock(donor_cytosol, "mat2b_donors_precursor", U)
start[donor_precursor] = 0 * U

donor_entry, donor_decay, donor_ribosomes, donor_start = donor_translation(
    "mat2b_donors_", 74 * U / 1_000_000, True,
    (600 * 10 / 334) / T, donor_precursor,
)
start.update(donor_start)
parts += (donor_entry, donor_decay, donor_ribosomes)
parts += (
    DonorDelivery(incoming=donor_precursor, ready=beta, speed=1 / T).named(
        "mat2b_donors_arrival"
    ),
)
