"""Link PEMT and nuclear methyl transfer to MTR, CBS and adenosine salvage.

Compare net SAH removal with and without ADK at fixed homocysteine
demand. Each hydrolysis returns one sulfur backbone and one adenosyl
unit. Synthesis recaptures both when downstream sinks are limited.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cbs import homocysteine
from runs.contributions.l07_kmt2a import sah
from runs.contributions.l08_ent1 import cyt as adenosine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ReversibleSahHydrolase(Component):
    source = (
        "P23526 RHEA:21708 PMID 10933798. PMID 1939191 bovine liver "
        "enzyme at pH 7, 25 C supports reversibility. Assume rapid "
        "nucleocytosolic exchange of the PEMT SAH cohort, distinct "
        "from the EMG1 inventory. Retain enzyme-bound NAD and buffer "
        "water. Illustrative dilute rates with synthesis favored twofold "
        "at equal unit stocks, 1/T cleavage at unit enzyme as for CBS. "
        "No thermodynamic calibration."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    sulfur: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    condensation = parameter(2 / (U * U * T), nonnegative=True)
    split = cycle(rate=hydrolysis * enzyme * substrate,
                  per_cycle=[move(1, substrate, sulfur), form(1, nucleoside)], publish_extent=True)
    join = cycle(rate=condensation * enzyme * nucleoside * sulfur,
                 per_cycle=[move(1, sulfur, substrate), spend(1, nucleoside)], publish_extent=True)


active = cell.stock(cytosol, "active_ahcy_tetramer", U)
# AHCY forms a 4-chain enzyme. Mature AHCY counts particles.
# Scale the nominal particle supply by its number of chains.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
ahcy_assembly = homomer(
    "AHCY", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=True, association=2 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P23526 (AHCY), RHEA:21708, PMID 19177456, 28647132, 9586999. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    ReversibleSahHydrolase(enzyme=active, substrate=sah, nucleoside=adenosine, sulfur=homocysteine),
    synthesis(ahcy_assembly.chain, 4 * (0.1 * U / T), source="Assume steady supply at 1 U active tetramer."),
    degradation(active, 0.1 / T, source="Assume 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
parts = (*parts, *ahcy_assembly.parts)
start.update(ahcy_assembly.start)


# Methyl donor metabolism, translation of human AHCY.
# Reviewed UniProtKB 2026_04 P23526, GO:0005829 cytosol (IDA). Human S-adenosylhomocysteine
# hydrolase is a homotetramer (PMIDs 19177456 and 9586999). Hydrolysis gives homocysteine and
# adenosine (RHEA:21708, PMID 10933798). The reaction is reversible. Consider the monomer
# before tetramer formation. Count one active particle per tetramer. Adenosine removal and
# homocysteine remethylation can affect net flux without direct regulation of chromatin.
# Supply individual chains to the existing reversible assembly. Two dimers make one active
# tetramer. Retain the original tetramer loss and the existing precursor losses. Net SAH
# cleavage depends on adenosine and homocysteine removal. Methionine recycling can return
# sulfur to MAT2A. H3K27 writers in shared_cell.donor_limited() produce SAH without an assumed
# direct SAH inhibition term.
# Human Protein Atlas hepatocytes, ENSG00000101444 at 6 nCPM. Assume one U of mature message
# per million normalized counts across the transcriptome. This is a relative scenario weight.
# It does not determine a protein concentration, isoform or steady replacement rate. Keep the
# initial protein stocks unchanged.
# RefSeq Select NM_000687.4 matches the reviewed length of 432 residues. Borrow 10 residues/s
# from human translation reporters (Morisaki et al., PMID 27313040). Assume 600 s/T. Each
# completed chain frees one shared ribosome. Start with mature message.
# Assume rapid cytosolic availability after translation.

from runs.processing_clients import translated_product as donor_translation
from runs.protein_turnover import Synthesis as DonorSupply

donor_previous, = (
    part for part in parts
    if isinstance(part, DonorSupply) and part.protein.key == ahcy_assembly.chain.key
)
parts = tuple(part for part in parts if part is not donor_previous)

donor_entry, donor_decay, donor_ribosomes, donor_start = donor_translation(
    "ahcy_donors_", 6 * U / 1_000_000, True,
    (600 * 10 / 432) / T, ahcy_assembly.chain,
)
start.update(donor_start)
parts += (donor_entry, donor_decay, donor_ribosomes)
