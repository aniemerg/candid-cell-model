"""Cytosolic CTP synthesis feeds PCYT2.

At matched UTP compare U6 extension and CDP-ethanolamine formation
across CTPS2 abundance. Transfer one glutamine amide to each pyrimidine
and hydrolyze one ATP. Count CTP with downstream cytidyl products.
GTP activates without being consumed. Buffer magnesium, water and protons.

MAR04194. P17812 CTPS1 sites share these substrates. PMC8501788
finds roughly fivefold higher CTP IC50 for isolated human CTPS1. Apply
only the ratio to the illustrative 1 U CTPS2 midpoint. PMID 20739275
reports lower UTP affinity for CTPS1. Assume twice the CTPS2 midpoint
and identical ATP, glutamine and GTP response for this comparison.

MAR04032. At low glutamine compare PCYT2 delivery with and without
free ammonium. One nitrogen enters CTP directly without glutamate
release. GLUL and NADSYN1 compete for the same deamination products.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_upb1 import ammonium
from runs.contributions.l05_snat1 import glutamine
from runs.contributions.l06_tpk1 import utp
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_cyclase import gtp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_sgpl1 import ctp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.oligomerization import homomer
from runs.processing_clients import translated_product
from runs.protein_turnover import degradation


class CytidineSynthesis(Component):
    source = (
        "Q9NRF8 RHEA:26426. PMID 20739275 human CTPS2 isolated from "
        "HEK293 cells, pH 8.1. Use annotated apparent ATP and UTP Km "
        "20 and 190 micromolar at local 100 micromolar/U. Assume unit "
        "U scales for glutamine, GTP activation and CTP feedback, and "
        "1/T turnover per active tetramer site as in PCYT2. Count sites in competent "
        "tetramers. Phosphorylation is implicit. No filament cooperativity. "
        "Q9NRF8 RHEA:16598, PMID 31873303 human CTPS2 domain organization. "
        "Assume direct ammonia access to synthetase without GTP activation "
        "only at glutamine-free sites. At fixed pH assume effective NHx "
        "midpoint 10 mM (GLUL scale 1 mM/U), comparable to NADSYN1. "
        "Use existing CTPS2 sites since 14100 total copies per hepatocyte "
        "(PMID 35579278) do not resolve active fraction."
    )
    enzyme: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    uridine: Stock = reads_amount(U)
    cytidine: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    relative_ic = parameter(5, within=(0.001, 1000))
    alternative_km = parameter(3.8 * U, within=(0.001, 1000))
    _capacity = turnover * regulator / (1 * U + regulator) * donor / (1 * U + donor)
    _shared = _capacity * atp / (0.2 * U + atp) * uridine
    _rate = _shared * enzyme / (1.9 * U + uridine)
    _other = _shared * alternative / (alternative_km + uridine)
    nhx_half = parameter(10 * U, within=(0.001, 1000))
    _vacant = turnover * enzyme * (1 * U) / (1 * U + donor)
    direct = cycle(
        rate=_vacant * nitrogen / (nhx_half + nitrogen) * atp / (0.2 * U + atp)
             * uridine / (1.9 * U + uridine) * (1 * U) / (1 * U + cytidine),
        per_cycle=[move(1, uridine, cytidine), spend(1, nitrogen), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    synthesize = cycle(rate=_other * (relative_ic * (1 * U)) / (relative_ic * (1 * U) + cytidine),
                       per_cycle=[move(1, uridine, cytidine), move(1, donor, acid),
                                  move(1, atp, adp), form(1, pi)], publish_extent=True)
    convert = cycle(rate=_rate * (1 * U) / (1 * U + cytidine),
                    per_cycle=[move(1, uridine, cytidine), move(1, donor, acid),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_ctps2_sites", U)
ctps1 = cell.stock(cytosol, "active_ctps1_sites", U)
reaction = CytidineSynthesis(enzyme=active, alternative=ctps1, uridine=utp, cytidine=ctp, donor=glutamine,
                             acid=glutamate, atp=atp_c, adp=adp_c, pi=phosphate_c, regulator=gtp,
                             nitrogen=ammonium)
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=ammonium).named("cytosolic_ammonium_access"),
    degradation(ctps1, 0.05 / T, source="Borrow CTPS2 active lifetime."),
    degradation(active, 0.05 / T, source="Borrow 20 T illustrative PRPS2 lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, ctps1: 0 * U}


# Human CTPS1, UniProtKB P17812. Cytosolic fraction only (PMID 24503052). Dimers and tetramers
# are reported (PMIDs 20739275 and 28459447). Assume two dimers form one competent tetramer.
# One chain supplies one site only after assembly. Dissociation spends four free sites to
# recover two dimers. Keep the original loss on active sites.
# Human Protein Atlas hepatocytes, ENSG00000171793, 94.9 nCPM. Use one U of mature message per
# million nCPM as a reference. Whole-gene RNA does not determine the location, oligomer
# distribution or active fraction. A preexisting message pool supplies single chains via
# shared ribosomes. Protein starts are unchanged. Steady production can differ from the former
# effective supply.
# RefSeq Select NM_001905.4 matches the 591-residue reviewed chain. Borrow 10 residues/s from
# human reporter data (Morisaki et al., PMID 27313040). Assume 600 seconds per T, rapid
# soluble folding and no inter-isoform assembly.
# The first CTPS1 sites require translation and two assembly steps. They can divert UTP, ATP
# and glutamine from CTPS2 while retaining the weaker product response reported in PMID
# 34583994.
ctps1_assembly = homomer(
    "CTPS1", cytosol, ctps1, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.1 / T, occupancy=0 / U, loss=0.05 / T,
    source="P17812, PMID 28459447. Assembly kinetics and precursor losses are assumed.",
)
ctps1_entry, ctps1_decay, ctps1_translation, ctps1_start = translated_product(
    "ctps1_pyrimidine_", 94.9 * U / 1_000_000, True,
    (600 * 10 / 591) / T, ctps1_assembly.chain,
)
parts += (ctps1_entry, ctps1_decay, ctps1_translation, *ctps1_assembly.parts)
start.update(ctps1_start)
start.update(ctps1_assembly.start)


# Human CTPS2, UniProtKB Q9NRF8. Cytosolic fraction only (PMID 24503052). Dimers and tetramers
# are reported (PMIDs 20739275 and 31873303). Assume two dimers form one competent tetramer.
# One chain supplies one site only after assembly. Dissociation spends four free sites to
# recover two dimers. Keep the original loss on active sites.
# Human Protein Atlas hepatocytes, ENSG00000047230, 29.1 nCPM. Use one U of mature message per
# million nCPM as a reference. Whole-gene RNA does not determine the location, oligomer
# distribution or active fraction. A preexisting message pool supplies single chains via
# shared ribosomes. Protein starts are unchanged. Steady production can differ from the former
# effective supply.
# RefSeq Select NM_175859.3 matches the 586-residue reviewed chain. Borrow 10 residues/s from
# human reporter data (Morisaki et al., PMID 27313040). Assume 600 seconds per T, rapid
# soluble folding and no inter-isoform assembly.
# The initial CTPS2 sites can supply CTP before new tetramers form. The existing glutamine and
# ammonium routes use the same sites. CTP feedback changes turnover without consuming a
# tetramer.
ctps2_assembly = homomer(
    "CTPS2", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.1 / T, occupancy=0 / U, loss=0.05 / T,
    source="Q9NRF8, PMID 31873303. Assembly kinetics and precursor losses are assumed.",
)
ctps2_entry, ctps2_decay, ctps2_translation, ctps2_start = translated_product(
    "ctps2_pyrimidine_", 29.1 * U / 1_000_000, True,
    (600 * 10 / 586) / T, ctps2_assembly.chain,
)
parts += (ctps2_entry, ctps2_decay, ctps2_translation, *ctps2_assembly.parts)
start.update(ctps2_start)
start.update(ctps2_assembly.start)
