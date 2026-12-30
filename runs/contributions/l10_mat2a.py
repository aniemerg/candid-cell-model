"""In a nuclear MAT2A scenario, methionine supplied by MTR or BHMT2
can replenish KMT2A donor at the expense of MARS1 substrate. Each ATP
contributes adenosyl to SAM and releases Pi plus PPi to cytosolic pools.
Assume rapid small-solute exchange, buffered water, potassium and Mg.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_elp3 import met
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l07_kmt2a import sam
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearMethionineActivation(Component):
    source = (
        "P31153 RHEA:21080. Purified human MAT2A, PMC8315116 Fig. 3, "
        "supports noncompetitive SAM inhibition against both substrates. "
        "Model active dimer sites without MAT2B. Assume independent "
        "unit substrate midpoints and half inhibition at initial 4 U SAM. "
        "Use 1/T maximal turnover, no conversion from purified enzyme s^-1."
    )
    sites: Stock = reads_amount(U)
    met: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    feedback = parameter(4 * U, within=(0.001, 1000))
    activate = cycle(
        rate=turnover * sites * met / (1 * U + met) * atp / (1 * U + atp)
             * feedback / (feedback + sam),
        per_cycle=[spend(1, met), spend(1, atp), form(1, sam), form(1, pi), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_mat2a_sites", U)
route = NuclearMethionineActivation(sites=active, met=met, atp=atp_c, sam=sam,
                                    pi=phosphate_c, ppi=ppi)
parts: tuple[Component, ...] = (
    route, 
    synthesis(active, 0.05 * U / T, source="Assume balanced import of 1 U assembled sites."),
    degradation(active, 0.05 / T, source="Borrow MTR illustrative mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_mat2a = measured_lifetime("MAT2A", active)
parts = life_mat2a.renew(parts)
start.update(life_mat2a.start)


# Methyl donor metabolism, translation of human MAT2A.
# Reviewed UniProtKB 2026_04 P31153, GO:0005634 nucleus (IDA, PMID 25900080). Human MAT2A uses
# methionine and ATP to produce S-adenosylmethionine (SAM), phosphate and diphosphate
# (RHEA:21080). A catalytic dimer has two sites and can bind one MAT2B chain (PMIDs 10644686,
# 23189196 and DOI 10.1021/acs.biochem.1c00672). A larger human assembly is also reported
# (PMID 25075345). Consider the dimeric form and count two accessible site equivalents per
# free dimer. Its substrate methionine is also needed for translation.
# In shared_cell.donor_limited(), SAM made from methionine and ATP serves the EZH1 and EZH2
# H3K27 transfers and the competing K4 writer. Count two nuclear chains per dimer and two
# catalytic sites. Free sites plus twice the MAT2B complex count the assembled chains. Only
# free sites enter the reverse step. The lifetime owner still selects active site loss. RNA
# supply replaces its calculated birth rate.
# Human Protein Atlas hepatocytes, ENSG00000168906 at 46.3 nCPM. Assume one U of mature
# message per million normalized counts across the transcriptome. This is a relative scenario
# weight. It does not determine a protein concentration, isoform or steady replacement rate.
# Keep the initial protein stocks unchanged.
# RefSeq Select NM_005911.6 matches the reviewed length of 395 residues. Borrow 10 residues/s
# from human translation reporters (Morisaki et al., PMID 27313040). Assume 600 s/T. Each
# completed chain frees one shared ribosome. Start with mature message.
# Assume cytosolic maturation before nuclear entry. Total mean transit time is 1 T. Carrier
# and energy demands and transit losses are omitted.

from runs.processing_clients import translated_product as donor_translation
from runs.protein_turnover import Synthesis as DonorSupply
from runs.expression_sources import Delivery as DonorDelivery
from runs.expression_inventory import cytosol as donor_cytosol
from runs.contributions.l09_turnover import Access as DonorAccess
from runs.oligomerization import homomer as donor_assembly

donor_previous, = (
    part for part in parts
    if isinstance(part, DonorSupply) and part.protein.key == active.key
)
parts = tuple(part for part in parts if part is not donor_previous)

mat2a_assembly = donor_assembly(
    "MAT2A", nucleus, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.1 / T, occupancy=0 / U, loss=0.05 / T,
    source="MAT2A P31153. Reversible assembly and precursor loss rates are assumed.",
)
# Keep the active site allocation already owned by l04_mat2b.mat2a_free_access.
parts += tuple(
    part for part in mat2a_assembly.parts
    if not (isinstance(part, DonorAccess) and part.pool.key == active.key)
)
start.update(mat2a_assembly.start)

donor_precursor = cell.stock(donor_cytosol, "mat2a_donors_precursor", U)
start[donor_precursor] = 0 * U

donor_entry, donor_decay, donor_ribosomes, donor_start = donor_translation(
    "mat2a_donors_", 46.3 * U / 1_000_000, True,
    (600 * 10 / 395) / T, donor_precursor,
)
start.update(donor_start)
parts += (donor_entry, donor_decay, donor_ribosomes)
donor_mature = cell.stock(donor_cytosol, "mat2a_donors_mature", U)
start[donor_mature] = 0 * U
parts += (
    DonorDelivery(incoming=donor_precursor, ready=donor_mature, speed=2 / T).named(
        "mat2a_donors_maturation"
    ),
)
parts += (
    DonorDelivery(incoming=donor_mature, ready=mat2a_assembly.chain, speed=2 / T).named(
        "mat2a_donors_arrival"
    ),
)
