"""IRBP carries 11-cis-retinol from the Muller cohort to cones, where an
NAD-dependent dehydrogenase makes the cone chromophore.

R-HSA-2465934 (Reactome human release 99, the retinoid cycle in cones) is a
BlackBoxEvent for the translocation of 11cROL from Muller cells to cones,
with RBP3 (P10745, IRBP) as the catalyst group; its own references
PMID 3170584 and PMID 2542268 are taken from the packet as data. l11_rbp3
already runs the other two IRBP legs, RPE 11-cis-retinAL to rods and rod
all-trans-retinol back to the RPE. The intraretinal cone leg is absent and
is not the same molecule: the retina hands cones the alcohol, and only cones
can use it.

  PMID 12367507 (Mata, Radu, Clemmons, Travis, Neuron 2002 36:69-80):
  cone-dominant retinas isomerize all-trans-retinol to 11-cis-retinol
  outside the RPE, release it, and cones oxidize it to 11-cis-retinal;
  rods do not use the alcohol. PMID 2602363 (Jones, Crouch, Wiggert,
  Cornwall, Chader, PNAS 1989 86:9606-9610): isolated cones recover
  sensitivity after bleaching when given 11-cis-retinol, rods only with
  11-cis-retinal. PMID 23143415 (Kaylor et al., Nat Chem Biol 2013
  9:30-36): DES1/DEGS1 is a candidate Muller-cell all-trans to
  11-cis-retinol isomerase. That isomerization is lumped into the
  effective Muller supply here and is replaceable by its own owner.

What changes and what another component sees. muller_11_cis_retinol falls
while cone_11_cis_retinal rises. The transfer takes sites from
interphotoreceptor_irbp_sites, the pool l11_rbp3 already shares between the
rod and RPE legs through its own access policy, so at fixed IRBP those two
legs see fewer free sites while this leg is loaded, and the sites return on
delivery. The cone oxidation debits the shared nad_plus and forms nadh
(l06_ldh4), which every other dehydrogenase on that pool sees, so the cone
leg is not only a retinoid bookkeeping change.

Suggested comparison, not run here: at a fixed Muller 11-cis-retinol supply
vary the cone dehydrogenase cohort between 0 and 1 U, and compare cone
11-cis-retinal with rod chromophore arrival in l11_rbp3 at matched free
IRBP. With the cohort at 0 the alcohol accumulates in the cone pool and
only the carrier competition remains.

Counts and boundaries. Each loaded carrier holds one retinoid and one
carrier site, and both are counted in the retinoid balance, as in l11_rbp3.
Each oxidation moves one retinoid from alcohol to aldehyde and one NAD+ to
NADH; protons are buffered as in RetinolOxidation. Following the l11_rbp3
boundary note these are paired boundary cohorts with shared bookkeeping,
not one cell running the Muller, cone and RPE programs at once. The cone
retinoids are kept distinct from rpe_11_cis_retinol and rpe_11_cis_retinal
(l11_rpe65) and from the rod chromophore (l03_rho), and from the 9-cis and
13-cis alcohols in l10_rdh11_cis and l10_rdh5.

Values. Measured: the released and cone-usable species is the 11-cis
alcohol, and the cone activity is NAD-dependent (PMID 12367507,
PMID 2602363); both come from chicken, ground squirrel and salamander
preparations, not human cones, so they fix the molecular form and cofactor,
not a human rate. Borrowed: 1/(U T) carrier loading and 2 T extracellular
residence in both directions from l11_rbp3; 0.25/(U U T) oxidation at unit
enzyme and unit cofactor from l08_hsd17b13, as l11_rpe65 borrows it for
RDH5; a 10 T enzyme lifetime from LRAT. Assumed: the source assigns no gene
to the cone 11-cis retinol dehydrogenase, so cone_active_11_cis_rdh is an
effective cone inner-segment activity, deliberately separate from RPE RDH5;
one mobile carrier site per retinoid, with no IRBP stoichiometry inferred;
the optional 0 U/T Muller supply absorbs subretinal all-trans-retinol
uptake and the DES1-type isomerization, and a 0 U start is the reference
condition for these optional retinal cohorts, not an unknown; no competing
Muller fate, such as the 11-cis-retinyl ester store, is declared here, so
the Muller pool is a reservoir until an owner adds one. No cone opsin pool
is declared, so pigment regeneration from this chromophore is left to a
later owner.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_hsd17b13 import RetinolOxidation
from runs.contributions.l11_rbp3 import IrbpTransfer, free as carrier
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ConeHandoff(IrbpTransfer):
    source = (
        "P10745 with PMID 12367507 and PMID 2602363. Keep the l11_rbp3 "
        "assumptions: free retinoids only, apical release lumped into "
        "loading and unloading into uptake, directional trapping over a "
        "short pulse, here by the cone oxidation below. Carry the 11-cis "
        "alcohol, the species the retina releases to cones, not the "
        "aldehyde the RPE sends to rods."
    )


class ConeCisOxidation(RetinolOxidation):
    source = (
        "PMID 12367507 NAD-dependent 11-cis-retinol oxidation in cones. "
        "Borrow the HSD17B13 0.25/(U U T) hazard at unit enzyme and unit "
        "cofactor, as l11_rpe65 does for RDH5, and draw NAD+ from the "
        "shared l06_ldh4 pool without adding a second policy to it. The "
        "effective enzyme cohort absorbs the unassigned gene identity and "
        "any inner-segment compartmentation."
    )


muller, loaded, alcohol, retinal, rdh = (
    cell.stock(cytosol, name, U) for name in (
        "muller_11_cis_retinol", "irbp_11_cis_retinol", "cone_11_cis_retinol",
        "cone_11_cis_retinal", "cone_active_11_cis_rdh",
    )
)
parts: tuple[Component, ...] = (
    ConeHandoff(source_pool=muller, carrier=carrier, loaded=loaded, recipient=alcohol).named("irbp_to_cone"),
    ConeCisOxidation(enzyme=rdh, alcohol=alcohol, aldehyde=retinal, oxidized=nad, reduced=nadh).named("cone_cis_oxidation"),
    synthesis(muller, 0 * U / T,
              source="Optional daylight 11-cis-retinol from the Muller cohort, lumping "
                     "all-trans-retinol uptake and DES1-type isomerization (PMID 23143415)."),
    synthesis(rdh, 0 * U / T, source="Optional cone inner-segment cohort only."),
    degradation(rdh, 0.1 / T, source="Borrow LRAT 10 T mean lifetime, as in l11_rpe65."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (muller, loaded, alcohol, retinal, rdh)}
