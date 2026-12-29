"""O-GlcNAc on free PRKAG1 splits the gamma1 pool that AMPK assembly draws on.

UPM-P54619 asks, for PRKAG1 glycosylation, which step uses the active
form and what changes for its substrate or partner when the protein
switches state, with the protein conserved across states.

The modification. UniProtKB 2026_04 lists glycosylation as a PTM of
PRKAG1 P54619 with PMID 24563466 (Bullen, Balsbaugh, Chanda,
Shabanowitz, Hunt, Neumann and Hart, J Biol Chem 2014, 289(15):
10592-606, cultured mammalian cells and recombinant protein). What that
work establishes and this file uses: AMPK subunits including the gamma1
subunit carry O-GlcNAc, and OGT and AMPK regulate each other, so the
modification is nutrient-sensitive rather than constitutive. What it
does not fix is a rate, an occupancy, or an unambiguous activity change
for gamma1 specifically, so no activity multiplier is asserted here.
The conservative consequence that does follow from a reversible
modification of the free subunit is a split pool, and that is what is
implemented.

The step that uses the active form. l12_ampk_assembly's `form_a2b2g1`
spends free_prkag1 with free PRKAA2 and PRKAB2 to make the latent
alpha2-beta2-gamma1 trimer that l05_gamma1 primes at the activation loop
(LKB1-STRAD-MO25, ATP, AMP-enhanced) into active_ampk_a2b2g1. That
active form is the one the existing substrate steps read: eEF2K in
l05_gamma1 and ACC2 in l05_gamma1_acc and l03_prkaa2_acc2, GYS1 in
l06_gamma1_gys1, ULK1 in l09_gamma1_ulk. So what changes for the
partner and substrate when the subunit switches state is assembly
supply: while a share of gamma1 carries O-GlcNAc it is not available to
`form_a2b2g1`, so less latent trimer is made, less active AMPK follows
from the same priming, and those substrates are phosphorylated less.
OGA reverses the modification, so the subunit returns and nothing is
destroyed.

Assumed, and the main replaceable choice: that the O-GlcNAc form of the
free subunit does not enter the trimer. PMID 24563466 reports the
modification on subunits in cells and does not test assembly of the
modified free subunit, so this is an assumption of this implementation,
not a measurement. Setting the writer's `addition` to 0 recovers the
previous cell exactly. An alternative reading, in which the modified
subunit assembles normally and instead changes the trimer's catalytic
rate, would need a second trimer cohort and is deliberately not built.

Reuse. The writer, eraser, donor and recycling route already exist:
`active_ogt` and `active_oga_isoform1` with their supply and loss in
l02_oga, UDP-GlcNAc and UDP in l02_glycan, and free GlcNAc returning to
NAGK through l09_hexb. This file subclasses l02_oga's CytosolicGlcNAc
rather than writing a second O-GlcNAc mechanism, so the two site cohorts
compete for the same donor and the same two enzymes, as OGT already
competes with ALG13 for UDP-GlcNAc. Material is accounted on both legs:
one UDP-GlcNAc spent and one UDP formed per site added, one free sugar
released per site removed, and the subunit moved rather than consumed.

Rates. Borrowed, none measured for PRKAG1: the matched 1/(U U T)
addition and 1/(U T) removal hazards that l02_oga assumes on the NAGK
scale for its accessible serine cohort. They order the two directions
and are not a prediction of site occupancy. The effect is conditional on
hexosamine supply, since the addition leg reads the shared UDP-GlcNAc
pool, and on OGT and OGA abundance.

Policies added with their stocks, in the declaring files, because this
change adds a second spender to each: free_prkag1 in l12_ampk_assembly
(alongside the PRKAA2 and PRKAB2 policies already there) and UDP-GlcNAc
in l02_glycan, which several components already spent without one.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_glycan import donor, udp
from runs.contributions.l02_oga import CytosolicGlcNAc, oga, ogt
from runs.contributions.l09_hexb import sugar
from runs.contributions.l12_ampk_assembly import one as free_prkag1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GammaOneGlcNAc(CytosolicGlcNAc):
    source = (
        "P54619 PTM glycosylation, UniProtKB 2026_04, with PMID 24563466 "
        "(J Biol Chem 2014, cultured mammalian cells): AMPK subunits "
        "including gamma1 carry O-GlcNAc and OGT and AMPK regulate each "
        "other, so this is a nutrient-sensitive, reversible state of the "
        "same protein. Measured: the modification and its reversibility by "
        "OGA. Borrowed: l02_oga's matched 1/(U U T) addition and 1/(U T) "
        "removal at unit enzyme and donor, on the NAGK scale; no site "
        "stoichiometry or rate is reported for PRKAG1. Assumed: one "
        "effective site per subunit, and that the modified free subunit is "
        "held out of alpha2-beta2-gamma1 assembly, which PMID 24563466 does "
        "not test. The subunit is moved between states and never consumed; "
        "one UDP-GlcNAc becomes one UDP per addition and one free GlcNAc "
        "goes to NAGK per removal. Both enzymes are retained and keep their "
        "supply and loss in l02_oga."
    )


modified = cell.stock(cytosol, "o_glcnac_prkag1", U)
parts: tuple[Component, ...] = (
    GammaOneGlcNAc(writer=ogt, eraser=oga, bare=free_prkag1, modified=modified,
                   donor=donor, nucleotide=udp, released=sugar).named("l11b_prkag1_oglcnac"),
)
start: dict[Stock, Quantity] = {modified: 0 * U}
