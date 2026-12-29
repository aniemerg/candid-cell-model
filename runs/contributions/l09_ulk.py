"""Nutrient-limited initiation upstream of the shared LC3 closure step.

AMPK-primed cyclin Y with CDK16 (l04_ccny) now facilitates the same
AMPK-dependent priming of ULK1 as MAPK15, so an AMPK pulse reaches
autophagy through that complex as well. See EnergyActivation for the
evidence and the assumed response. Implemented, not exercised.

R03 CPX-373 Description, ECO:0000353. Russell et al., Nat Cell Biol
2013 doi:10.1038/ncb2757 link nutrient limitation to ULK-dependent
Beclin-1 phosphorylation in ATG14L complexes in mammalian cells.
Separate phosphorylation from subsequent cargo loading. Count one
Beclin-containing patch per cargo packet without assigning a human
residue number or absolute vesicle size.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_ccny import bound as ccny_cdk16
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_ampk import active as ampk
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l09_turnover import Access, Process, free as proteasome
from runs.contributions.l10_alpha2 import active as alpha2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UnpairedAtg13(Component):
    source = (
        "Q9BSB4 PMID 19597335. ATG101 protects ATG13 from proteasomal "
        "turnover. Assume protection begins at HORMA pairing. Lump "
        "licensing into presentation without assigning an E3. At the "
        "initial 0.5 U free proteasome capacity, 0.2/(U T) reproduces "
        "the former 0.1/T free loss before allocation. Follow ULK1 "
        "assembly and peptide equivalents alongside occupied slots."
    )
    client: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    binding = parameter(0.2 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * client * available,
                    per_cycle=[spend(1, client), spend(1, available), form(1, busy)],
                    publish_extent=True)


busy_atg13 = cell.stock(cytosol, "proteasome_atg13", U)
peptides_atg13 = cell.stock(cytosol, "atg13_peptide_equivalents", U)


class Initiation(Component):
    source = (
        "CPX-373 GO:0004674. Assume active ULK at nutrient limitation, "
        "one ATP per patch phosphorylation. Resolve local lipid signaling "
        "and recruitment separately in l09_pi3p. "
        "Assume separate phosphatase capacity in excess. At unit amounts "
        "each step runs at 1 U/T to resolve the delay before closure."
    )
    kinase: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(
        rate=activity * kinase * site * atp,
        per_cycle=[spend(1, site), spend(1, atp), form(1, primed), form(1, adp)],
    )


class EnergyActivation(Component):
    source = (
        "Reactome R-HSA-5665868 and Kim et al. PMID 21258367, glucose "
        "starvation in mammalian cells. Use the activation direction "
        "only for this nutrient-limited cohort. Lump AMPK phosphorylation "
        "sites into one ATP equivalent. Assume a 1 T activation time "
        "at unit active AMPK and ATP, matching Beclin priming. "
        "Assume phosphatase excess, 10 T mean persistence."
    )
    # R-HSA-5672011. Use one exchangeable AMP per docked AMPK.
    # Approximate rapid AMP capture during encounter, with ATP and
    # ADP competition on the illustrative l10_ampk 0.5 U scale.
    # At unit AMP, no competing nucleotide and unit regulator,
    # docking takes 1 T on average. Assume a 2 T abort time.
    # Q8TD08, PMC6187625: MAPK15 associates with the ULK complex
    # and enhances AMPK-dependent ULK1 activity in cultured human
    # cells. Model facilitation of productive transfer after docking.
    # Direct substrate unknown, so retain the AMPK ATP charge only.
    # Assume at most twofold gain and half occupancy at 1 U active
    # MAPK15, the same amount scale as the starting ULK cohort.
    facilitator: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    # Q8ND76, PMID 32098961 (Dite et al. 2020, Nat Commun; protein
    # microarrays, in vitro kinase assays and cultured human cells):
    # AMPK phosphorylates cyclin Y at Ser326, that mark promotes its
    # binding to CDK16 and stimulates the kinase, CCNY/CDK16 is
    # sufficient to promote autophagy and is necessary for efficient
    # AMPK-dependent autophagy. The CDK16 substrate in autophagy is
    # not identified there, so, as for MAPK15 above, the complex is a
    # facilitator of productive transfer after docking and carries no
    # ATP charge of its own. Reuse the same form and bound: at most a
    # twofold gain, with half occupancy at 0.1 U, the free CDK16 that
    # l04_ccny starts with, since the whole competent cyclin pulse
    # there is 0.2 U. The two facilitators act independently, which is
    # an assumption; no rate is taken from the paper. The complex is
    # read and retained, so it also keeps pausing NSF in l09_cdk16.
    cyclin: Stock = reads_amount(U)
    cyclin_half = parameter(0.1 * U, within=(0.001, 1000))
    _gain = (1 + facilitator / (half + facilitator)) * (1 + cyclin / (cyclin_half + cyclin))
    # R-HSA-5672008 and PMID 21819378. PMC5604869 supports
    # activation-loop autophosphorylation. Assume AMPK priming
    # precedes this step for the selected cohort. Treat local ULK1
    # proximity as fixed within the primed assembly, leaving cis
    # versus trans unresolved. Match 1 T priming at unit ATP.
    intermediate: Stock = reads_amount(U)
    loop_rate = parameter(1 / (U * T), nonnegative=True)
    # OmniPath P54646-O75385, PMID 21205641. AMPK directly
    # phosphorylates ULK1 in mammalian nutrient stress. Test the
    # existing optional alpha2-beta1-gamma3 trimer alongside alpha1.
    # Subunit choice and equal kinetic constants are hypotheses.
    # Reserve the full trimer, temporarily unavailable for PLIN2.
    alpha2: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1.5 / (U * T), nonnegative=True)
    abort = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(0.1 / T, nonnegative=True)
    # OmniPath Q9UGI9-O75385. PRKAG3 is regulatory within the
    # alpha2 trimer. PMID 26542978 Fig 7, FLAG-tagged gamma variants
    # at 5 mM ATP, reports little direct AMP activation for gamma3.
    # Keep nucleotide protection in l10_alpha2 and make docking
    # independent of additional AMP. Retain 1 T unit encounter
    # from the gamma2 reference condition. No free gamma catalysis.
    gamma3_binding = parameter(1 / (U * T), nonnegative=True)
    bind_alpha2 = cycle(
        rate=gamma3_binding * alpha2 * resting,
        per_cycle=[spend(1, alpha2), spend(1, resting), form(1, second)],
    )
    release_alpha2 = cycle(rate=abort * second,
                           per_cycle=[spend(1, second), form(1, alpha2), form(1, resting)])
    prime_alpha2 = cycle(
        rate=activity * second * atp * _gain,
        per_cycle=[spend(1, second), spend(1, atp), form(1, intermediate),
                   form(1, adp), form(1, alpha2)], publish_extent=True)
    associate = cycle(
        rate=capture * regulator * resting * signal / (signal + atp + adp + 0.5 * U),
        per_cycle=[spend(1, regulator), spend(1, resting), spend(1, signal), form(1, docked)],
    )
    dissociate = cycle(rate=abort * docked,
                       per_cycle=[spend(1, docked), form(1, regulator), form(1, signal), form(1, resting)])
    prime_ulk = cycle(rate=activity * docked * atp * _gain,
                     per_cycle=[spend(1, docked), spend(1, atp), form(1, intermediate),
                                form(1, adp), form(1, regulator), form(1, signal)])
    activate = cycle(rate=loop_rate * intermediate * atp,
                     per_cycle=[spend(1, intermediate), spend(1, atp), form(1, active), form(1, adp)])
    # The starting active cohort carries both phosphates. Lump
    # removal by excess phosphatases into a single reset event.
    relax = cycle(rate=reset * active,
                  per_cycle=[spend(1, active), form(1, resting), form(2, pi)])


class InitiationAssembly(Component):
    source = (
        "O75143 and PMC7337493, reconstituted human ULK complexes. "
        "Use basal FIP200:ULK1:ATG13 stoichiometry 2:1:1 and one "
        "ATG101 per ATG13. Assume HORMA pairing precedes productive "
        "scaffolding. Free ULK1 is not available for Beclin priming. "
        "Choose 1 T association at unit partners, omitting disassembly "
        "and partner recovery after commitment to disposal."
    )
    atg13: Stock = reads_amount(U)
    atg101: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    ulk: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * atg13 * atg101,
                 per_cycle=[spend(1, atg13), spend(1, atg101), form(1, pair)])
    recruit = cycle(rate=association * pair * dimer,
                    per_cycle=[spend(1, pair), spend(1, dimer), form(1, scaffold)])
    assemble = cycle(rate=association * scaffold * ulk,
                     per_cycle=[spend(1, scaffold), spend(1, ulk), form(1, resting)],
                     publish_extent=True)


atg13, atg101, dimer, ulk, pair, scaffold = (
    cell.stock(cytosol, name, U) for name in (
        "free_atg13", "free_atg101", "free_fip200_dimer", "unassembled_ulk1",
        "atg13_atg101_pair", "atg13_atg101_fip200_dimer",
    )
)
second = cell.stock(cytosol, "ampk_alpha2_gamma3_ulk1_complex", U)
pre_loop = cell.stock(cytosol, "ampk_primed_ulk1_before_t180", U)
mapk15 = cell.stock(cytosol, "active_mapk15", U)
docked = cell.stock(cytosol, "pampk_amp_ulk1_complex", U)
resting = cell.stock(cytosol, "resting_ulk1_atg13_fip200_atg101", U)
kinase = cell.stock(cytosol, "active_ulk1_atg13_fip200_atg101", U)
site = cell.stock(cytosol, "unprimed_beclin_atg14_sites", U)
primed = cell.stock(cytosol, "primed_beclin_atg14_sites", U)
client = cell.stock(cytosol, "pending_bulk_autophagy_cargo", U)
initiation = Initiation(kinase=kinase, site=site, primed=primed,
                        atp=atp_c, adp=adp_c).named("ulk_initiation")
parts: tuple[Component, ...] = (
    initiation,
    Access(pool=second).named("alpha2_ulk1_access"),
    Access(pool=docked).named("ampk_ulk1_access"),
    synthesis(mapk15, 0 * U / T, source="Conditional MAPK15 activity pulse."),
    degradation(mapk15, 0.1 / T, source="Assume 10 T active lifetime like ULK relaxation."),
    EnergyActivation(alpha2=alpha2, second=second, intermediate=pre_loop, facilitator=mapk15,
                     cyclin=ccny_cdk16, signal=amp, docked=docked, regulator=ampk, resting=resting, active=kinase, atp=atp_c, adp=adp_c, pi=phosphate_c),
    InitiationAssembly(atg13=atg13, atg101=atg101, pair=pair, dimer=dimer,
                       scaffold=scaffold, ulk=ulk, resting=resting),
    # Equal 0.316 U intermediates give approximately 0.1 U/T
    # assembly initially. Balance each free input against assembly
    # plus 0.0316 U/T idle loss. Protect incorporated subunits.
    *(synthesis(s, 0.1316 * U / T, source="Replace former intact assembly supply plus free loss.")
      for s in (atg13, atg101, dimer, ulk)),
    *(degradation(s, 0.1 / T, source="Assume 10 T unincorporated lifetime.")
      for s in (atg101, dimer, ulk)),
    UnpairedAtg13(client=atg13, available=proteasome, busy=busy_atg13),
    Process(bound=busy_atg13, free=proteasome, products=peptides_atg13).named("process_atg13"),
    *(Access(pool=s).named("ulk_assembly_access_" + s.key.replace(".", "_"))
      for s in (atg13, atg101, dimer, ulk)),
)
# Supply site, lipid and client together for the scarcity cohort. Preclustered
# cargo bypasses initiation. Site plus primed plus recruited stays fixed as cargo moves
# through clustered, closed and lysosome-delivered states.
start: dict[Stock, Quantity] = {second: 0 * U, pre_loop: 0 * U, mapk15: 0 * U, docked: 0 * U, resting: 0 * U, kinase: 1 * U, site: 0 * U, primed: 0 * U, client: 0 * U}

start.update({s: 0.316 * U for s in (atg13, atg101, dimer, ulk, pair, scaffold)})

start.update({busy_atg13: 0 * U, peptides_atg13: 0 * U})
