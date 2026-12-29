"""R-HSA-5340320. Give GLTP the ER face, and let ER GBA2 use it.

The record moves a glycosphingolipid from the plasma membrane to the
ER membrane with GLTP in the cytosol between them, and says it is one
example of GSL transfer rather than a dedicated route. The plasma
membrane half is already here: l08_atp10d adds a GLTP exchange on the
inner leaflet GlcCer that ATP10D flips, beside the lysosomal face of
l08_atp10b and the Golgi face in l08_gltp. The ER membrane is the one
face of that set the cell did not have, so it is added here on the same
carrier rather than as a second transfer protein.

One carrier, four faces. l08_gltp owns the free and loaded GLTP stocks,
their supply, their loss and their 2/T encounter ceiling, and this file
only instantiates its exchange class again. Because all four faces draw
one free carrier under that one ceiling, adding the ER face competes
with the lysosomal, Golgi and plasma-membrane faces instead of adding
capacity, and the direction is set by the standing leaflet amounts, not
imposed: GLTP has no energy source here and l08_gltp assigns it none.
Net plasma membrane to ER transfer therefore happens only while the ER
leaflet is the emptier one, which is what the hydrolase below keeps it.

Evidence by kind. Measured: PMID 15329726 (Malinina et al. 2004,
Nature) solved human GLTP with lactosylceramide and is the basis for
one occupied pocket, already used in l08_gltp; PMID 17105344 (Malinina
et al. 2006, PLoS Biol) showed that liganding is controlled by the
glycolipid acyl structure, so the single pooled GlcCer species here
cannot represent selectivity between chains, and equal activity per U
across faces stays an assumption; PMID 17980653 (Tuuf and Mattjus 2007,
human cells) located GLTP intracellularly and found that changing it
changes sphingolipid synthesis, which is the read-out this file
connects to; PMID 23250757, already cited in l11_gba2, places GBA2 on
both the cytosolic Golgi and ER faces. Borrowed: every rate. The
exchange keeps l08_gltp's 1/(U T) extraction and 0.5/T release, and the
ER hydrolase keeps l11_gba2's 1 U membrane half-response and 1/T
turnover. Assumed: the Golgi to ER split of GBA2, taken as a half-sized
ER cohort because no split is measured, and the generic GSL of the
record read as GlcCer, which is the only GLTP cargo in this cell.
Unknown, not zero: the hepatocyte GLTP abundance of 5.31e4 copies per
cell (PMID 35579278, EV2 Tab3 row 9651) is not converted to U, since
neither a volume nor an active fraction is fixed here, so l08_gltp's
0.5 U free carrier stands.

What changes and who sees it. The plasma membrane inner leaflet falls
and the ER cytosolic leaflet rises, each by one GlcCer per completed
pair of exchange steps, and the loaded carrier is counted in the GlcCer
balance as l08_gltp already requires. Because the carrier is shared,
ATP10D flipping at the surface, ATP10B at the lysosome and the Golgi
acceptor all slow when the ER face is loaded.

What uses the delivered cargo. l11_gba2 selects the Golgi fraction of
GBA2 only and leaves the ER fraction aside; this file supplies it. ER
GBA2 hydrolyses the delivered GlcCer to ceramide and glucose, one each,
and the ceramide goes to the ER ceramide pool of l12_osbp, which CERT
carries to the Golgi for SGMS1 to make sphingomyelin. So a GlcCer taken
off the plasma membrane reaches sphingomyelin synthesis, which is the
direction PMID 17980653 reports for GLTP level in human cells, and the
glucose joins the cytosolic pool of l08_trarg1. The same ER cohort can
also release lithocholate from the conditional glucosyl-lithocholate
conjugate of l11_gba2, which now has two cohorts drawing it, so one
allocation policy is added at its declaration there.

Not included. Return of ER leaflet GlcCer to the lumen, any vesicular
route between these membranes, and the acyl-chain selectivity of
liganding. The ER leaflet pool starts empty, a cell with no GSL on that
face in this scenario rather than an unknown.

Compare plasma membrane inner leaflet GlcCer, ER leaflet GlcCer, ER and
Golgi ceramide and sphingomyelin at matched ATP10D as ER GBA2 varies,
including zero, and with the Golgi cohort removed. Count GlcCer across
both surface leaflets, the lysosomal leaflets, the Golgi and ER
leaflets and the loaded carrier, plus one glucose and one ceramide per
hydrolysis. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_gltp import GltpAccess, GltpExchange, bound, free
from runs.contributions.l08_trarg1 import glucose
from runs.contributions.l11_gba2 import GlycosideHydrolysis, acid, conjugate
from runs.contributions.l12_osbp import er as er_ceramide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


# Declared here with their starting amounts. ER species are labelled
# under the cytosol handle with an er_ prefix, as in l08_gltp's Golgi
# pool and l05_gba3's ER GalCer.
leaflet = cell.stock(cytosol, "er_cytosolic_leaflet_glccer", U)
enzyme = cell.stock(cytosol, "er_active_gba2", U)
parts: tuple[Component, ...] = (
    GltpExchange(free=free, occupied=bound, membrane=leaflet).named("l08b_er_gltp"),
    # GLTP extraction and ER GBA2 both draw this leaflet, so it carries
    # one policy, here where it is declared, with l08_gltp's ceiling.
    GltpAccess(pool=leaflet).named("l08b_er_glccer_access"),
    GlycosideHydrolysis(enzyme=enzyme, lipid=leaflet, cer=er_ceramide, conjugate=conjugate,
                        acid=acid, sugar=glucose).named("l08b_er_gba2_hydrolysis"),
    synthesis(enzyme, 0.01 * U / T, source="Balance an assumed half-sized ER cohort at 0.5 U."),
    degradation(enzyme, 0.02 / T, source="Borrow the l11_gba2 Golgi cohort loss rate."),
)
start: dict[Stock, Quantity] = {leaflet: 0 * U, enzyme: 0.5 * U}
