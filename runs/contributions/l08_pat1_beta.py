"""MAR11307. PMID 19789362, human Caco-2 apical PAT1 competition
by 5-aminolevulinate (7.1 mM inhibition midpoint). Use as a proxy
for uptake at 0.1 mM/U. Reuse the external and internal tracer
pools in l11_tspo2 with TSPO2 absent in this apical case. Compare
ALAD substrate as luminal proline rises. Two tracer molecules
per porphobilinogen and one proton per PAT1 entry.

MAR07589. doi:10.1113/jphysiol.2008.164228 Fig 2A, PAT1
taurine uptake Km 7.5 mM in oocytes. Use TauT 38 µM/U bath.
Compare Na/Cl use as the two uptake modes compete with increasing
taurine at fixed pH. Each PAT1 entry brings one proton. Include
MCT7 return when tracking the extracellular taurine balance.

MAR06866, RHEA:29461. Choose intestinal apical SLC36A1,
separate from the lysosomal cohort. PMID 19074966 supports
beta-alanine uptake in PAT1-expressing oocytes at acidic pH.
Assume a permissive inward proton gradient in this short pulse,
competition among three alanine forms and a finite luminal input.

MAR07645, RHEA:28905. Boll et al. (2002), PAT1 oocyte
transport of D-alanine, supports D-isomer access. Count D-alanine
separately from L-alanine and beta-alanine. In a mixed pulse
D-alanine diverts PAT1 from beta-alanine and can supply Asc-1
exchange against glycine.

MAR05077. Select SLC36A1, retaining the proton omitted by the
reconstruction. PMID 7932648 human Caco-2 uptake supports proton
drive for L-alanine. Apply the PAT1 one-proton assumption to it.
At equal alanine input compare AARS1 and LAT2 delivery as exterior
protons vary. Include all three alanine extents plus net proline in the proton balance.

MAR05087. PMC1134881 Fig 7 reports PAT1 proline efflux in
oocytes, including efflux without external amino acids. Restrict
to the basal mode, omitting glycine trans-stimulation. Use a
one-proton symport in either direction. Compare EPRS1 substrate
as bath proline changes. Net loss from cytosol equals bath gain.

Compare CARNS1 capture and ABAT delivery as exterior acid varies.
Use the common extracellular beta-alanine handle. Omit serum
CNDP1 in an intestinal scenario. Each entry transfers one proton
with one beta-alanine without changing totals across the two sides.
"""
# MAR08929, Q7Z2H8. Human PAT1 accepts D-proline (Chen et al.
# 2003). Assume equal D and L apparent proline midpoints in
# the brush-border pulse. D-proline competes for proton uptake
# and reduces L-proline delivery to EPRS1. No D-form charging.
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_cndp1 import beta as bath
from runs.contributions.l08_asc1_ser import d_in, d_out
from runs.contributions.l11_tspo2 import outside as tracer, ala
from runs.contributions.l08_taut import tau_o, taurine
from runs.contributions.l08_prot import bath as pro_out, free
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_lat2 import alanine, outside_ala
from runs.contributions.l10_mct1 import h_in, h_out
from runs.contributions.l12_upb1 import beta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetaAlanineEntry(Component):
    source = (
        "Choose a low-affinity PAT1 comparison scale of 5 mM "
        "at 0.1 mM/U as in PAT2. Borrow lysosomal PAT1 1/T ceiling "
        "and assume independent proton activation at 1 U without pH mapping."
    )
    active: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    do: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    lo: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    po: Stock = reads_amount(U)
    to: Stock = reads_amount(U)
    ti: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    ka = parameter(71 * U, within=(0.001, 1000))
    kt = parameter((7500 / 38) * U, within=(0.001, 1000))
    dpo: Stock = reads_amount(U)
    dpi: Stock = reads_amount(U)
    # Match assumed 5 mM beta-alanine scale at Asc-1's 20 µM/U.
    d_half = parameter(250 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(50 * U, within=(0.001, 1000))
    # Assume minimal stereoselectivity between alpha-alanine forms.
    # Assume proline shares beta-alanine's 5 mM scale. Symmetric
    # proton-dependent substrate weights at 1 U reference acid.
    _base = turnover * active / (
        1 * U + donor * (1 + ao / ka + to / kt + (external + po + dpo) / half + (do + lo) / d_half)
        + acceptor * pi / half
    )
    _available = _base * donor
    ala_entry = cycle(
        rate=_available * ao / ka,
        per_cycle=[move(1, ao, ai), move(1, donor, acceptor)], publish_extent=True,
    )
    taurine_entry = cycle(
        rate=_available * to / kt,
        per_cycle=[move(1, to, ti), move(1, donor, acceptor)], publish_extent=True,
    )
    pro_release = cycle(
        rate=_base * acceptor * pi / half,
        per_cycle=[move(1, pi, po), move(1, acceptor, donor)], publish_extent=True,
    )
    d_pro_entry = cycle(
        rate=_available * dpo / half,
        per_cycle=[move(1, dpo, dpi), move(1, donor, acceptor)], publish_extent=True,
    )
    pro_entry = cycle(
        rate=_available * po / half,
        per_cycle=[move(1, po, pi), move(1, donor, acceptor)], publish_extent=True,
    )
    import_l = cycle(
        rate=_available * lo / d_half,
        per_cycle=[move(1, lo, li), move(1, donor, acceptor)], publish_extent=True,
    )
    import_d = cycle(
        rate=_available * do / d_half,
        per_cycle=[move(1, do, di), move(1, donor, acceptor)], publish_extent=True,
    )
    uptake = cycle(
        rate=_available * external / half,
        per_cycle=[move(1, external, internal), move(1, donor, acceptor)], publish_extent=True,
    )


dpro_out = cell.stock(cytosol, "outside_d_proline", U)
dpro = cell.stock(cytosol, "d_proline", U)
carrier = cell.stock(cytosol, "apical_pat1", U)
route = BetaAlanineEntry(active=carrier, external=bath, internal=beta, donor=h_out, acceptor=h_in,
                        di=d_in, do=d_out, li=alanine, lo=outside_ala, pi=free, po=pro_out,
                        dpo=dpro_out, dpi=dpro, to=tau_o, ti=taurine, ao=tracer, ai=ala)
parts: tuple[Component, ...] = (
    Access(pool=tracer).named("external_aminolevulinate_access"),
    route, Access(pool=d_out).named("external_d_alanine_access"),
    synthesis(carrier, 0 * U / T, source="Optional brush-border pulse."),
    degradation(carrier, 0.05 / T, source="Assume PAT1 illustrative 20 T residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, dpro: 0 * U, dpro_out: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carrier).named("bl_l08_pat1_beta_carrier_access"),
)
