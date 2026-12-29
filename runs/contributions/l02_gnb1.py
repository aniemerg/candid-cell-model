"""Nucleotide-dependent CCT release links GNB1 folding to Go supply.

Reactome R-HSA-6814119, R-HSA-6814121 and R-HSA-6814124. Count CCT net of its resident nucleotide.
Assume exchange clears old ADP before loading, one productive ring
cycle and four ATP per client based on high-affinity sites (PMID
23041314). This is a scenario cost, with neither all-ring hydrolysis
nor repeated attempts resolved. PMID 16717095 supports PDCL:GNB
release before gamma association.
Model R-HSA-8850544 at the nucleotide-state level only. Retain
l12_pdcl three-mark competence, omitting optional S25 occupancy
in the four-site Reactome record (R-HSA-6814409). Do not charge
a fourth CK2 transfer. Assume the three-mark
PDCL pool is already primed. PMID 25675501 resolves a beta:CCT binary
complex as well as a ternary complex. Allow initial CCT capture
even when other folding cohorts occupy all PDCL.
Allow PDCL retention during capture and reuse the
immature dimer route of l12_gng2 for lipid processing and delivery.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l02_folding import cct
from runs.contributions.l02_gnb5 import pdcl
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_gng2 import gamma
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaOneRelease(Component):
    source = (
        "Split GNB5 2 T delay into equal ATP hydrolysis and ADP release waits. "
        "Assume 1 T cooperative loading at 1 U ATP with first-order "
        "dependence on nucleotide availability. Allow both beta pathways "
        "unit hazards before sharing PDCL and gamma."
    )
    client: Stock = reads_amount(U)
    cage: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    binary: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    hydrolyzed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    folding = parameter(1 / T, nonnegative=True)
    opening = parameter(1 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    helper_access = share(helper, capacity=limit * helper, grant=proportional)
    gamma_access = share(gamma, capacity=limit * gamma, grant=proportional)
    engage = cycle(rate=capture * client * cage,
                   per_cycle=[move(1, client, binary), spend(1, cage)])
    recruit = cycle(rate=recruitment * binary * helper,
                    per_cycle=[move(1, binary, captured), spend(1, helper)])
    load = cycle(rate=binding * captured * atp,
                 per_cycle=[move(1, captured, loaded), spend(4, atp)])
    pair = cycle(rate=association * intermediate * gamma,
                 per_cycle=[move(1, intermediate, paired), spend(1, gamma)],
                 publish_extent=True)


client = cell.stock(cytosol, "nascent_gnb1", U)
binary = cell.stock(cytosol, "gnb1_cct", U)
captured = cell.stock(cytosol, "pdcl_gnb1_cct", U)
loaded = cell.stock(cytosol, "pdcl_gnb1_cct_atp", U)
hydrolyzed = cell.stock(cytosol, "pdcl_gnb1_cct_adp", U)
intermediate = cell.stock(cytosol, "pdcl_gnb1", U)
paired = cell.stock(cytosol, "pdcl_gnb1_gng2_immature", U)
assembly = BetaOneRelease(client=client, cage=cct, helper=pdcl, binary=binary, captured=captured, loaded=loaded,
                          hydrolyzed=hydrolyzed, atp=atp_c, adp=adp_c, pi=phosphate_c, intermediate=intermediate,
                          gamma=gamma, paired=paired)
parts: tuple[Component, ...] = (assembly,)
# Shift 0.1 U from folded beta into client at fixed GNG2 and compare
# dimer insertion. Count four adenylates per loaded or hydrolyzed unit, one CCT per
# binary, captured, loaded or hydrolyzed unit and one PDCL in each downstream
# intermediate including PDCL-bound GNG2. Scarce PDCL can delay ACTB via binary.
start: dict[Stock, Quantity] = {hydrolyzed: 0 * U, client: 0 * U, binary: 0 * U, captured: 0 * U, loaded: 0 * U, intermediate: 0 * U, paired: 0 * U}
