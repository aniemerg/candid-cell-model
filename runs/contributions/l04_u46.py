"""Supply nuclear tri-snRNPs from finite recyclable particles.

R03 CPX-26418 Description and roster (ECO:0005547, inferred). Count
one U4 and one U6 particle per pair, with Q8WWY3 implicit in competent
material. Human p110 recycling assays and association data (PMID 12032085)
place SART3 on U6 and U4/U6 but outside the tri-snRNP. Release this
transient chaperone upon U5 entry. Model pre-existing closed cohorts
over 4 T, omitting particle synthesis and turnover. Unit stocks start
unassociated to expose the delay. All rates are assumed, chosen to give
order-one transitions per T at unit availability on the RNA maturation
timescale. No measured intracellular abundances or seconds implied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, share, reads_amount, spend
from runs import delivery_sources
from runs.contributions import l04_prespliceosome as prespliceosome
from runs.nuclear_inventory import cell, nucleus
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.protein_turnover import synthesis, degradation


class Pairing(Component):
    source = "CPX-26418, PMID 12032085. Track the SART3-assisted recycling route only."
    chaperone: Stock = reads_amount(U)
    u6: Stock = reads_amount(U)
    carried: Stock = reads_amount(U)
    u4: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    annealing = parameter(2 / (U * T), nonnegative=True)
    capture = cycle(
        rate=association * chaperone * u6,
        per_cycle=[spend(1, chaperone), spend(1, u6), form(1, carried)],
    )
    anneal = cycle(
        rate=annealing * carried * u4,
        per_cycle=[spend(1, carried), spend(1, u4), form(1, pair)],
    )


class TriParticle(Component):
    source = "CPX-26418 Description. Assume concerted U5 entry and SART3 return."
    chaperone: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    u5: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    loading = parameter(2 / (U * T), nonnegative=True)
    join = cycle(
        rate=loading * pair * u5,
        per_cycle=[spend(1, pair), spend(1, u5), form(1, chaperone), form(1, tri)],
        publish_extent=True,
    )


class SpliceDemand(Component):
    source = (
        "CPX-26421 Description and 8RC0 roster support complete U5. Human "
        "pre-B cryo-EM (doi:10.1038/s41422-018-0094-7) retains the U4/U6.U5 "
        "particle before remodeling. Use remodeled U2 engagements as cohort demand. "
        "Track committed particles without claiming catalysis or RNA products."
    )
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    loose: Stock = reads_amount(U)
    # CPX-2391, PMC125249. Human HeLa extract depletion separates
    # 110 kDa SART1-dependent spliceosome recruitment from particle
    # integrity. Treat docking as concerted SART1 capture. Assume
    # release on abort or stabilization, without resolving later
    # residence. Compare 0.1 and 1 U for loose and committed particles.
    # One SART1 per loose particle. PMID 35579278 hepatocyte totals
    # (84,400 copies) do not determine free nuclear abundance in U.
    sart1: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    # HeLa splicing extracts, doi:10.1038/nsmb.1718. PRP4K promotes
    # stable B assembly through PRP6 and PRP31 phosphorylation. Count one
    # effective site per protein, rapid second transfer and implicit
    # phosphate disposal during recycling. Only the U1-unresolved branch
    # distinguishes this stage. Assume 1 T stabilization at unit kinase
    # and ATP versus 2 T dissociation, like SART3 recycling timescales.
    stabilize = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(loose, capacity=ceiling * loose, grant=proportional)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    use = cycle(
        rate=turnover * sart1 * tri * (actb + aldh2),
        per_cycle=[spend(1, tri), spend(1, sart1), form(1, loose)],
    )
    abort = cycle(rate=release * loose, per_cycle=[spend(1, loose), form(1, sart1), form(1, tri)])
    commit = cycle(
        rate=stabilize * kinase * loose * atp,
        per_cycle=[spend(1, loose), spend(2, atp), form(1, committed), form(1, sart1), form(2, adp)],
        publish_extent=True,
    )


class ParticleReturn(Component):
    source = (
        "O75643 RHEA:13065, PMID 23045696. Human Brr2 couples U4/U6 "
        "disruption to its active helicase cassette. Pool B formation "
        "with activation. Assume rapid U5 association, one effective "
        "ATP per successful release, rapid nucleotide exchange and "
        "buffered water. No microscopic ATP stoichiometry inferred."
    )
    committed: Stock = reads_amount(U)
    u4: Stock = reads_amount(U)
    u5: Stock = reads_amount(U)
    u6: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    # Split the former 1 T delay into equal intervals at 1 U active
    # enzyme and ATP. Compare 0.1 and 1 U helicase at matched pre-B.
    # Include activated in U5 and U6 totals only. U4 can rejoin SART3
    # before late recovery, and KIN17 sees activated throughput only.
    activity = parameter(2 / (U * U * T), nonnegative=True)
    recovery = parameter(2 / T, nonnegative=True)
    unwind = cycle(
        rate=activity * helicase * atp * committed,
        per_cycle=[spend(1, committed), spend(1, atp), form(1, u4), form(1, activated),
                   form(1, adp), form(1, phosphate)],
        publish_extent=True,
    )
    release = cycle(
        rate=recovery * activated,
        per_cycle=[spend(1, activated), form(1, u5), form(1, u6)],
        publish_extent=True,
    )


sart1 = cell.stock(nucleus, "available_sart1", U)
loose = cell.stock(nucleus, "loose_major_tri_snrnp", U)
kinase = cell.stock(nucleus, "active_prpf4b", U)
pre_b = cell.stock(nucleus, "pre_b_committed_particles", U)
activated = cell.stock(nucleus, "activated_u5_u6", U)
helicase = cell.stock(nucleus, "active_snrnp200", U)
sart3 = cell.stock(nucleus, "sart3_free", U)
u4 = cell.stock(nucleus, "u4_snrnp", U)
u5 = cell.stock(nucleus, "u5_snrnp", U)
u6 = cell.stock(nucleus, "u6_snrnp", U)
carried = cell.stock(nucleus, "sart3_u6", U)
pair = cell.stock(nucleus, "sart3_u4_u6", U)
tri = cell.stock(nucleus, "u4_u6_u5", U)
retained = cell.stock(nucleus, "cajal_u4_u6_u5", U)
pairing = Pairing(chaperone=sart3, u6=u6, carried=carried, u4=u4, pair=pair)
assembly = TriParticle(chaperone=sart3, pair=pair, u5=u5, tri=retained)
demand = SpliceDemand(sart1=sart1, actb=prespliceosome.actb_a, aldh2=prespliceosome.aldh2_a, tri=tri,
                      committed=pre_b, loose=loose, kinase=kinase, atp=atp_c, adp=adp_c)
recovery = ParticleReturn(committed=pre_b, u4=u4, u5=u5, u6=u6, activated=activated,
                          helicase=helicase, atp=atp_c, adp=adp_c, phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    pairing, assembly, demand, recovery,
    synthesis(kinase, 0.1 * U / T, source="Assume balanced nuclear PRP4K supply."),
    degradation(kinase, 0.1 / T, source="Borrow Brr2 lifetime of 10 T."),
    synthesis(helicase, 0.1 * U / T, source="Effective nuclear supply of competent Brr2."),
    degradation(helicase, 0.1 / T, source="Borrow nuclear DDX46 mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {
    sart1: 1 * U, retained: 0 * U, loose: 0 * U, kinase: 1 * U,
    activated: 0 * U, helicase: 1 * U,
    sart3: 1 * U, u4: 1 * U, u5: 1 * U, u6: 1 * U,
    carried: 0 * U, pair: 0 * U, tri: 0 * U, pre_b: 0 * U,
}


# Human SNRNP200 (UniProtKB O75643, GO:0005634 nucleus, IDA, PMID 22720776) supplies
# ParticleReturn.
# Human SNRNP200 (Brr2) is the spliceosomal RNA helicase involved in U4 release. Consider one
# competent remodeling capacity per chain in the presence of a suitable spliceosome. The free
# protein cannot stand in for an entire particle. PMID 22720776, 23045696 and 35241646.
# Supply one competent helicase capacity per chain. U4 release still depends on the underlying
# spliceosomal particle. Combine entry and attainment of competence in one delivery route.
# Human Protein Atlas hepatocytes, ENSG00000144028, 53.7 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 2136/400 T from the UniProt chain length. Select SNRNP200
# in expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "SNRNP200", helicase, location="nucleus", route="entry",
    resident=True, residues=2136, ncpm=53.7, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
