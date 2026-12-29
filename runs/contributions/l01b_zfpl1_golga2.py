"""UPB-O95159-Q08379. ZFPL1 holds the GM130 matrix at the cis-Golgi.

PMID 18323775 (Chiu et al. 2008, EMBO J; depletion and rescue in
cultured cells, direct binding assays): ZFPL1 is an integral
cis-Golgi membrane protein that binds GM130 (GOLGA2) directly.
Without ZFPL1 the cis-Golgi matrix proteins collect in the
intermediate compartment, cis-Golgi reassembly after brefeldin A is
impaired and cargo enters the Golgi more slowly. Wild-type ZFPL1
rescues and mutants that cannot bind GM130 do not. No affinity or
rate was measured.

One membrane ZFPL1 anchors one assembled GM130:GRASP65 pair
(l11_proctsc_tether matrix). An anchored pair cannot separate into
GM130 and GRASP65 until ZFPL1 leaves, and it tethers arriving
carriers by the same two routes and at the same rates as a free
pair: p115 docking of charged COPII cohorts and COG-assisted
tethering of COPI-positive carriers (l11_copi_cis_tether). So at
fixed GM130 and GRASP65 more assembled matrix is present with ZFPL1
and more cargo enters the Golgi, the direction reported. Less GM130
returns to the free pool that AKAP450, the mitotic sites and GRASP65
pairing draw on. ZFPL1 starts at zero, so nothing changes until it
is supplied.

Assumed: the reported loss of matrix to the intermediate compartment
is represented only as easier separation of unanchored pairs, not as
a second location. Anchored pairs are outside the mitotic GM130
routes of l11_gm130_reset and l11_mitotic_gm130. One ZFPL1 per pair,
and ZFPL1 loss acts on the free protein only. Hepatocyte totals near
43800 ZFPL1 and 201000 GM130 copies per cell (PMID 35579278) are
whole-cell values and set no amount here. Count each anchored,
docked and tethered state once toward ZFPL1, GM130 and GRASP65.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l11_copi_cis_tether as copi
from runs.contributions import l11_proctsc_tether as copii
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixAnchor(SkaPairing):
    source = (
        "PMID 18323775 direct ZFPL1:GM130 binding. Rates assumed: "
        "1/(U T) encounter at unit partners and 2 T residence, the "
        "values l11_proctsc_tether uses for GM130 with GRASP65."
    )


class AnchoredDocking(copii.P115Capture):
    source = (
        "Same law and values as the free-matrix p115 docking of "
        "l11_proctsc_tether. An equal rate is assumed. The anchored "
        "pair is returned at release."
    )


class AnchoredCisTether(copi.CisCarrierTether):
    source = (
        "Same law and values as the free-matrix carrier tether of "
        "l11_copi_cis_tether. An equal rate is assumed. The anchored "
        "pair and the COG site are returned on escape or fusion."
    )


zfpl1, anchored, docked, tethered = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cis_golgi_zfpl1", "cis_golgi_zfpl1_gm130_grasp65",
    "proctsc_copii_trappii_rab1b_uso1_zfpl1_gm130_grasp65",
    "cis_tethered_proctsz_zfpl1_gm130_grasp65_cog",
))
# Mathieson PMID 29449567 hepatocyte ZFPL1 half-lives 59.007 and
# 63.402 h. Use their mean at the assumed 10 min/T of l02_akap9 for
# free ZFPL1 only. Borrowed from liver, not measured for this state.
loss = 0.693147 / (61.2045 * 6 * T)
parts: tuple[Component, ...] = (
    MatrixAnchor(first=copii.matrix, second=zfpl1, pair=anchored).named("l01b_zfpl1_golga2_anchor"),
    AnchoredDocking(patch=copii.charged, matrix=anchored, uso=copii.tether, docked=docked,
                    pair=copii.bound, coat=copii.free, exchange=copii.gef,
                    cargo=copii.arrived).named("l01b_zfpl1_golga2_p115_docking"),
    AnchoredCisTether(carrier=copi.arrived, matrix=anchored, sites=copi.cog, tethered=tethered,
                      snare=copi.complete, destination=copi.golgi, spent=copi.bundle,
                      alternate=copi.ready, used=copi.cis).named("l01b_zfpl1_golga2_cis_tether"),
    Access(pool=zfpl1).named("l01b_zfpl1_access"),
    Access(pool=anchored).named("l01b_zfpl1_gm130_grasp65_access"),
    synthesis(zfpl1, 0 * U / T, source="Optional cis-Golgi ZFPL1 supply."),
    degradation(zfpl1, loss, source="Hepatocyte proxy for free membrane ZFPL1."),
)
# Compare Golgi arrival of both carrier cohorts and docked AKAP450
# across ZFPL1 at fixed GM130, GRASP65, p115 and COG sites.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
