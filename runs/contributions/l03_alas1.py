"""P13196 RHEA:12921. Follow PLP-loaded ALAS1 site equivalents in a
liver-like setting. Reuse the ALAS2 route from matrix ALA onward.
PMC3143606 supports heme-dependent LONP1 turnover of mature ALAS1
in human liver cells. Use newly made matrix heme b as a proxy for
accessible heme. PBG connects to PPIX via l10_urod, l03_cpox and l03_ppox.

CPX-6177 mitochondrial ClpXP (Complex Portal human table line 720,
ECO:0000353): twelve CLPX O76031 and fourteen CLPP Q16740, PMID
15522782, PMID 31056398. Purified human CLPP is a stable heptamer
that forms the active double ring only with CLPX (Kang et al., J Biol
Chem 2005). The barrel owned here is now paired from two heptamers
in a step that needs a free CLPX ring and falls apart without one.
CLPX therefore limits ClpXP twice, as the unfoldase on each client
and as the partner that keeps barrels closed. Rings held on ALAS2
loading or TFAM packaging leave fewer barrels for ALAS1 and ATP5F1B.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_alas2 as ala
from runs.contributions.l02_clpx import active as clpx
from runs.contributions.l09_turnover import Access
from runs.contributions.l03_fech import product
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HepaticALA(Component):
    source = (
        "Borrow ALAS2 0.31 U succinyl-CoA and 1 U glycine midpoints "
        "and 1/T turnover. Assume basal loss 0.1/T at unit LONP1 and "
        "saturating ATP. Model heme feedback via ClpXP. Buffer protons and water. "
        "Charge one ATP as lower bound per degradation."
    )
    enzyme: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    made: Stock = reads_amount(U)
    heme: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    barrel: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    decarboxylation = parameter(2 / T, nonnegative=True)
    loss = parameter(0.1 / (U * T), nonnegative=True)
    condense = cycle(
        rate=turnover * enzyme * donor / (0.31 * U + donor) * amino / (1 * U + amino),
        per_cycle=[spend(1, donor), spend(1, amino), form(1, free), move(1, enzyme, intermediate)],
        publish_extent=True,
    )
    # MAR04657 and PMC2895239. Keep PLP-bound 2-amino-3-oxoadipate
    # on ALAS1 after CoA departure. Assume two half-T waits at
    # saturation to preserve 1/T overall. Protect occupied sites.
    decarboxylate = cycle(
        rate=decarboxylation * intermediate,
        per_cycle=[move(1, intermediate, enzyme), form(1, gas), form(1, made)],
        publish_extent=True,
    )
    # R-HSA-9838035 PMID 27496948, heme-sensitive ClpXP recruitment
    # to ALAS1 in human hepatic cells. Resolve this feedback instead
    # of applying a second heme multiplier to LONP1. Assume one CLPX
    # ring on one CLPP barrel. Ignore heme depletion. At unit heme
    # and protease, capture at 0.1/T matches prior incremental loss.
    binding = parameter(0.2 / (U * U * T), nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    recruit = cycle(
        rate=binding * enzyme * ring * barrel * heme / (1 * U + heme),
        per_cycle=[spend(1, enzyme), spend(1, ring), spend(1, barrel), form(1, held)],
        publish_extent=True,
    )
    digest = cycle(
        rate=processing * held * atp / (1 * U + atp),
        per_cycle=[spend(1, held), form(1, ring), form(1, barrel), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    retire = cycle(
        rate=loss * protease * enzyme * atp / (1 * U + atp),
        per_cycle=[spend(1, enzyme), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


class BarrelPairing(Component):
    source = (
        "Assumed rates. With unit heptamers and unit free rings 1 U of "
        "barrels is held, and an uncapped barrel opens after a mean 1 T. "
        "The ring is read and retained. ATP binding by CLPX is buffered. "
        "Barrels engaged with a client elsewhere do not open."
    )
    heptamer: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    barrel: Stock = reads_amount(U)
    pairing = parameter(1 / (U * U * T), nonnegative=True)
    opening = parameter(1 / T, nonnegative=True)
    pair = cycle(rate=pairing * heptamer * heptamer * ring,
                 per_cycle=[spend(2, heptamer), form(1, barrel)], publish_extent=True)
    part = cycle(rate=opening * barrel, per_cycle=[spend(1, barrel), form(2, heptamer)])


intermediate = cell.stock(matrix, "alas1_plp_2_amino_3_oxoadipate", U)
active = cell.stock(matrix, "active_plp_alas1", U)
lon = cell.stock(matrix, "active_lonp1", U)
clpp = cell.stock(matrix, "free_clpp_barrel", U)
heptamer = cell.stock(matrix, "free_clpp_heptamer", U)
# Mathieson PMID 29449567 Data 2 row 910, non-dividing primary human
# hepatocytes: CLPP 110.201 and 109.209 h, gene level. Use the mean at
# the l03_slc25a13 clock of 10 min/T for heptamers and free barrels.
# Row 913 gives CLPX 31.473 and 32.516 h. l02_clpx owns ring turnover.
# Niu PMID 35579278 EV2 Tab3 row 2703: CLPX 5.14e5 copies per cell.
# No CLPP estimate was supplied, which is unknown and not zero.
clpp_loss = 0.693147 / (109.705 * 6 * T)
held = cell.stock(matrix, "clpxp_bound_alas1", U)
route = HepaticALA(enzyme=active, intermediate=intermediate, donor=ala.succinyl, amino=ala.glycine, free=ala.coa,
                   gas=ala.co2, made=ala.made, heme=product, protease=lon,
                   atp=atp_m, adp=adp_m, pi=phosphate, ring=clpx, barrel=clpp, held=held)
# Newly supplied LONP1 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_lonp1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as lonp1_location
from runs.nuclear_inventory import cell as lonp1_inventory
from runs.contributions.l09_turnover import Access as lonp1_access
lonp1_unloaded = lonp1_inventory.stock(lonp1_location, "lonp1_unloaded", U)
lonp1_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    route,
    Access(pool=active).named("free_alas1_access"), Access(pool=clpp).named("clpp_access"),
    BarrelPairing(heptamer=heptamer, ring=clpx, barrel=clpp).named("l03_clpp_barrel_pairing"),
    Access(pool=heptamer).named("free_clpp_heptamer_access"),
    # One supply for CLPP, as heptamers. It balances 1 U heptamers plus
    # 1 U barrels, three heptamer equivalents. Replaces a direct barrel
    # supply and a borrowed 20 T barrel loss. No Translation makes CLPP.
    synthesis(heptamer, clpp_loss * (3 * U), source="Balance unit heptamers and unit barrels."),
    degradation(heptamer, clpp_loss, source="Hepatocyte CLPP half-life proxy above."),
    degradation(clpp, clpp_loss, source="Hepatocyte CLPP half-life proxy above."),
    synthesis(active, 0.1 * U / T, source="Basal supply only. Inducible increment in l03_alas1_promoter."),
    synthesis(lonp1_unloaded, 0.05 * U / T, source="Assume unit assembled matrix protease."),
    degradation(lonp1_unloaded, lonp1_retirement, source="Assume 20 T mean lifetime."),
)
# At fixed substrate supply vary PPIX. Each extra ALAS1 retirement
# removes one site. Both ALAS isoforms supply two ALA per PBG.
start: dict[Stock, Quantity] = {intermediate: 0 * U, active: 1 * U, lon: 1 * U, clpp: 1 * U, held: 0 * U,
                                heptamer: 1 * U}
start[lonp1_unloaded] = 0 * U
parts = (*parts,
    lonp1_access(pool=lonp1_unloaded).named("bl_lonp1_unloaded_access"),
)
