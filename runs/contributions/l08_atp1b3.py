"""P54709. Optional alpha1-beta3 pump cohort assembled in the ER.

GO:0001671 and GO:0005890, PMID 10636900 (human isozymes in Xenopus
oocytes): alpha1-beta3 transports, and apparent internal Na+ affinity
follows the alpha isoform. PMID 9278390 (rat): beta3 is present in
adult liver and lung and is the only beta in pumps purified from C6
glioma, which accounts for membranes short of beta1. So a hepatocyte
like state can carry alpha1 pumps that l10_nak's beta1-FXYD6 cohort
does not count.

Compare Na removal, K recovery and cytosolic ATP use with and without
beta3 supply at fixed alpha1 chain supply. Three Na out, two K in and
one ATP to ADP and Pi per cycle. Count alpha1 in unassembled, dimer
and surface, beta3 in free, held, dimer and surface. Held also counts
one BiP. The alpha1 chains here are a separate optional supply. The
beta1 cohort keeps its lumped supply in l10_nak, so beta1 and beta3 do
not yet compete for one alpha1 pool.

Hepatocyte total 143090 ATP1B3 copies/cell (PMID 35579278 EV2 Tab3
row 4690, diploid ruler) includes ER, transit, surface and unpaired
chains and gives no active fraction, so it does not set U here.
Implemented without execution, illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l10_nak as nak
from runs.contributions.l05_ficd import adp_er, atp_er, bip
from runs.contributions.l08_atp1b2 import BetaTwoPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetaThreePairing(BetaTwoPairing):
    source = (
        "Borrow the l08_atp1b2 pairing law for beta3 with alpha1: BiP "
        "holds unassembled beta in the ER until an alpha arrives "
        "(PMID 8702846, Xenopus oocytes), one ER ATP per capture, "
        "pairing 1/(U T) and a 2 T lumped route to the surface. "
        "Pairing preference of alpha1 for beta1 over beta3 is not "
        "measured and not represented."
    )


class AlphaOneBetaThreePump(nak.SodiumPotassiumPump):
    source = (
        "PMID 10636900 supports transport by human alpha1-beta3. "
        "Borrow the l10_nak alpha1 reference law, 0.1 U/T at 3 U Na, "
        "2 U K, 1 U ATP and 1 U pump. Set gain to 1: the 1.5 gain "
        "there is a measured FXYD6 effect on alpha1-beta1 and no "
        "FXYD partner is assigned to this cohort. Assume the same "
        "linear ion and ATP dependence and no voltage term."
    )


alpha, beta, held, dimer, surface = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_unassembled_atp1a1", "er_unassembled_atp1b3", "er_bip_atp1b3",
        "er_atp1a1_atp1b3", "surface_atp1a1_atp1b3"))
parts: tuple[Component, ...] = (
    BetaThreePairing(alpha=alpha, beta=beta, chaperone=bip, held=held, dimer=dimer,
                     pump=surface, atp=atp_er, adp=adp_er).named("l08b_atp1b3_pairing"),
    AlphaOneBetaThreePump(
        active=surface, na_i=nak.sodium_in, na_o=nak.sodium_out, k_i=nak.potassium_in,
        k_o=nak.potassium_out, atp=nak.atp_c, adp=nak.adp_c, pi=nak.phosphate_c,
        gain=1).named("l08b_atp1a1_atp1b3_pump"),
    # Pairing and loss draw on each unassembled chain together.
    Access(pool=alpha).named("l08b_atp1a1_unassembled_access"),
    Access(pool=beta).named("l08b_atp1b3_unassembled_access"),
    *(synthesis(s, 0 * U / T, source="Optional chain supply, no message modeled.")
      for s in (alpha, beta)),
    degradation(alpha, 1 / T, source=(
        "Borrow l08_atp1b2: unassembled alpha lost within about 1 T.")),
    degradation(beta, 0.25 / T, source=(
        "Borrow l08_atp1b2: 4 T for free beta, none while on BiP.")),
    # Primary human hepatocyte ATP1A1 half-lives are 66.656 and 63.129 h
    # (PMID 29449567 Data 2 row 410). No hours per T is fixed for the pump
    # cohorts, so the l10_nak lifetime is kept for a like comparison.
    degradation(surface, 0.1 / T, source="Borrow the l10_nak surface lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
