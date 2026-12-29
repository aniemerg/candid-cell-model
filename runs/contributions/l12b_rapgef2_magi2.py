"""What does the MAGI2 scaffold do with PDZ-GEF1, and which GTPase answers?

Q9Y4G8 (RAPGEF2, variously nRap GEP, RA-GEF, PDZ-GEF1 or CNras-GEF)
with Q86UL8 (MAGI2, also S-SCAM). Three records carry the whole chain.
PMID 10548487 (Ohtsuka et al. 1999, Biochem Biophys Res Commun
265:38-44) isolated nRap GEP as an S-SCAM-binding protein, mapped a
C-terminal PDZ-binding motif on it alongside its PDZ, Ras-association
and Ras GEP domains, found it specific to rat brain, placed both
proteins together at cerebellar synaptic areas, and reported exchange
activity for Rap1. PMID 10608844 (Liao et al. 1999, J Biol Chem
274:37815-37820) showed that the human protein stimulates GDP/GTP
exchange on Rap1A in vitro and in cells and does neither for Ras.
PMID 11168587 (Mino et al. 2000, Genes Cells 5:1009-1016) confirmed
the scaffold contact with the MAGI-1/BAP1 isoform in cell-free and
intact-cell assays, found the protein in most tissues, and found that
PSD-95 and SAP97 do not bind it, so the contact is specific to this
scaffold family.

The consequence modeled. The association is not an endpoint: it puts a
Rap1A exchange factor on a scaffold, and PMID 10608844 says what the
factor then does. So the consequence built here is exchange activity
that only the scaffolded factor supplies, taking Rap1A from its GDP
form through a nucleotide-free intermediate to the GTP form, with the
factor retained and released at the end of each round. Rap1 is the
only target: the same record found no Ras binding and no Ras exchange,
so no Ras route is touched.

Improving the effective rate it meets. l05_rap1a folds all GEF
activity into one fixed GDP-release rate, which its own note says
absorbs unassigned exchange. That background is left exactly as it is
and this adds the identified, scaffold-localized increment on top of
it, in the same way l11_rapgef1 adds the CRK:C3G route and says so.
The whole recruitment and exchange cycle is reused from that module by
subclass, unchanged, so the two identified GEFs on this GTPase move
together and a revision to either reaches both. What the l05_rap1a
fixed rate still absorbs is every GEF that is neither C3G nor this
one, and any exchange that happens off a scaffold.

No new pools for either partner. PDZ-GEF1 already has a pool in the
cell: l01_afdn_rap2c declares it for the JAM-A/ZO-2/afadin assembly
that activates Rap2C at tight junctions, and owns its supply and loss.
That pool is reused here rather than duplicated, so the two
assemblies compete for one factor: a unit on the MAGI2 scaffold is not
at a tight junction, and Rap2C loading there falls when MAGI2 rises.
MAGI2 likewise keeps the single available pool of l12_magi2, which
l05_slit_adaptors also draws on, so scaffolding the GEF competes with
ADRB1 capture and internalization there and with the NPHS1/KIRREL
complex.

Which PDZ domain is not claimed. PMID 10548487 maps a PDZ-binding
motif on the factor but assigns no particular PDZ domain on the
scaffold, and the ADRB1 contact of l12_magi2 is specifically PDZ1.
Drawing both from the one available pool makes them compete for the
scaffold without asserting a shared interface, which is the same
restraint l01_afdn_rap2c states for its own partitioning.

What another component sees. More GTP-loaded Rap1A reaches every
consumer of that pool: KRIT1 release from the microtubule lattice in
l05_rap1a itself, the ARHGAP29 route of l06_arhgap29, l11_rap1_braf
and l11_adra2c. Each round spends one GTP from the shared l10_cyclase
pool and returns one GDP, and the GTPase keeps one nucleotide
throughout except in the nucleotide-free intermediate, which holds one
Rap1A and one factor.

Units and provenance. Measured: the S-SCAM contact and the PDZ-binding
motif (PMID 10548487); exchange on Rap1A and the absence of Ras
activity (PMID 10608844); the scaffold-family specificity (PMID
11168587). Borrowed: the entire 1/(U T) recruitment, 0.5/T escape and
1/(U T) exchange cycle from l11_rapgef1, which in turn borrows the
l05_rap1a unit encounter scale; two uses per T for shared pools from
l09_turnover. Assumed: one factor per scaffold, and that a scaffolded
factor completes a round before release, as l11_rapgef1 assumes. No
affinity, catalytic rate, copy number or brain measurement is
converted to U or T, and the brain-specific expression of the original
isolate is represented only by a run choosing to supply the factor.

Illustrative comparison, not a prediction. With GDP-Rap1A and GTP
supplied, give MAGI2 at 0, 0.5 and 1 U at fixed PDZ-GEF1 and compare
scaffolded factor, nucleotide-free intermediate, GTP-Rap1A, KRIT1
release and the tight-junction Rap2C loading that loses the same
factor. Then repeat at fixed MAGI2 with the factor varied.
Implemented and parse-checked only; not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_afdn_rap2c import gef
from runs.contributions.l05_rap1a import active, idle
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_rapgef1 import EndosomalC3G
from runs.contributions.l12_magi2 import free as scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScaffoldedRapGep(EndosomalC3G):
    source = (
        "PMID 10548487 gives the S-SCAM contact and a C-terminal "
        "PDZ-binding motif on the factor; PMID 10608844 gives GDP/GTP "
        "exchange on Rap1A and no activity toward Ras; PMID 11168587 "
        "confirms the contact with the MAGI-1 isoform and excludes "
        "PSD-95 and SAP97. None of them gives a rate, an affinity or a "
        "stoichiometry. Assume one factor per scaffold and reuse the "
        "l11_rapgef1 cycle unchanged: 1/(U T) recruitment, 0.5/T "
        "escape, and exchange that takes one GDP off and puts one GTP "
        "on while the factor stays bound and is released at the end. "
        "Only the scaffolded factor contributes; free factor does "
        "nothing here, which is what the scaffold is for. The fixed "
        "effective GDP release of l05_rap1a stays as the background "
        "for all unassigned exchange and is not altered."
    )


recruited = cell.stock(cytosol, "magi2_rapgef2", U)
empty = cell.stock(cytosol, "magi2_rapgef2_nucleotide_free_rap1a", U)
parts: tuple[Component, ...] = (
    # The scaffolded factor is this file's own pool and takes its one policy,
    # matching l11_rapgef1 for the sibling route. The MAGI2 pool, the
    # PDZ-GEF1 pool and GDP-Rap1A are all policed by their existing owners
    # (l05_slit_adaptors, l01_afdn_rap2c and l11_rapgef1); no policy for any
    # of them is added here, and neither partner gets a second supply or loss.
    Access(pool=recruited).named("l12b_magi2_rapgef2_access"),
    ScaffoldedRapGep(adaptor=scaffold, enzyme=gef, recruited=recruited, resting=idle,
                     empty=empty, loaded=active, gdp=gdp,
                     gtp=gtp).named("l12b_magi2_scaffolded_exchange"),
)
# Count one PDZ-GEF1 across the free pool, the tight-junction assembly of
# l01_afdn_rap2c, the scaffolded state and the nucleotide-free intermediate;
# one MAGI2 across its available pool, the ADRB1 pit and the scaffolded
# state; and one Rap1A in the intermediate alongside its own GDP, GTP,
# apo and KRIT1-bound states.
start: dict[Stock, Quantity] = {recruited: 0 * U, empty: 0 * U}
