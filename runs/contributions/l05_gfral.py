"""Q6UXV0 GFRAL. GDF15 recruits shared RET through a brainstem-
restricted coreceptor.

PMID 28846097, PMID 28846098 and PMID 28846099 (Nat Med 2017, cells
expressing human GFRAL with RET, and mouse hindbrain): GDF15 binds
GFRAL, needs RET, and raises ERK and AKT phosphorylation. Assembly as
one ligand dimer, two GFRAL and two RET follows the other GDNF-family
complexes (Li et al., eLife 2019, cryo-EM). GFRAL supply is off by
default, so the route exists only in a supplied area postrema or
solitary-tract neuron with an outside GDF15 pulse. GDF15 is a
circulating hormone and has no source inside this cell.

Recruited partner: free surface RET, shared with GDNF:GFR-alpha1 of
l11_gdnf and NRTN:GFR-alpha2 of l06_nrtn. Second steps: the borrowed
RAF to MEK1 relay, and one tyrosine mark on the shared GAB1 of
l09_pik3r1 that lets existing p85-p110 docking make PIP3 for AKT.
Hold GDNF fixed and vary GDF15 at fixed GFRAL. Compare free RET, GDNF
complexes left for DOK6, MEK1 activation and GAB1 marking. Each
complete complex holds one GDF15 dimer, two GFRAL and two RET, with
two ATP to ADP on activation and one per GAB1 mark.

Borrowed or assumed: every rate is the GDNF or MET model scale, with
no affinity difference assigned. The adaptor between RET and PI3K is
taken from RET Tyr1062 work on GDNF, not shown for GFRAL. Receptor
internalization and the aversive circuit response are outside this
cell. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_pik3r1 as gab, l11_gdnf as ref
from runs.contributions.l06_met_gab1 import MetGabSignal
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Gdf15Relay(ref.RetRelay):
    source = (
        "PMID 28846097 and PMID 28846099, GFRAL with RET and ERK "
        "phosphorylation. Borrow GDNF cooperative capture 1/(U² T), "
        "representative Tyr1062 activation 0.5/(U T) and the RAF relay "
        "at low combined receptor occupancy against its 0.5 U midpoint."
    )


class GfralGabSignal(MetGabSignal):
    source = (
        "PMID 28846097 AKT phosphorylation downstream of GFRAL and RET. "
        "Assume active RET marks GAB1 as in GDNF signaling through "
        "Tyr1062, with transient contact and release into the shared "
        "p85-competent pool. Borrow the MET 1/(U² T) unit-input scale."
    )


ligand, coreceptor, loaded, assembled, signaling = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "outside_gdf15_dimer", "surface_gfral", "gdf15_two_gfral",
        "gdf15_gfral_ret", "gdf15_gfral_ret_two_py1062",
    )
)
parts: tuple[Component, ...] = (
    Gdf15Relay(ligand=ligand, coreceptor=coreceptor, ret=ref.ret, loaded=loaded,
               assembled=assembled, signaling=signaling, raf=ref.raf,
               inactive=ref.substrate, active=ref.mek1, atp=ref.atp_c,
               adp=ref.adp_c).named("l05_gdf15_gfral_relay"),
    GfralGabSignal(receptor=signaling, adaptor=gab.adaptor, site=gab.site,
                   atp=ref.atp_c, adp=ref.adp_c).named("l05_gfral_gab1_mark"),
    # Ligand capture and first-order loss both draw on free GFRAL.
    Access(pool=coreceptor).named("l05_surface_gfral_access"),
    synthesis(coreceptor, 0 * U / T, source=(
        "Assumed. No Translation exists. Off outside the supplied "
        "hindbrain neuron, following brainstem-restricted expression."
    )),
    degradation(coreceptor, 0.05 / T, source="Assume 20 T free surface lifetime, as for free DOK6."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
