"""Cytosolic AK1 connects adenylate buffering to dADP allocation.

Compare NDPK use and AMPK input across dAMP pulses. Track ribose
and deoxyribose adenylates separately. Each exchange preserves both
counts and the total number of bound phosphates. Matrix dAMP remains
separate. AK6 and AK8 retain their own active cohorts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l05_txnrd1 import dadp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l01_dctd import dctp, dtdp, dttp
from runs.contributions.l02_glycan import udp
from runs.contributions.l02_rrm1 import datp
from runs.contributions.l06_tpk1 import utp
from runs.contributions.l10_cmpk1 import dcdp
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_srd5a3 import cdp
from runs.contributions.l12_sgpl1 import ctp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DualAdenylateExchange(Component):
    source = (
        "P00568 RHEA:24036, PMID 21080915 human isozyme comparison "
        "with ATP donor. Borrow apparent AMP and dAMP Km 2.4 and 18.1 "
        "mM at AK8 scale 1 mM/U. Assume 1 U ATP midpoint, same 0.3/T "
        "maximum as AK6 and unit equilibrium ratios with buffered Mg. "
        "All substrate pairs compete in one reversible denominator."
    )
    enzyme: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    deoxy: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    ddi: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    turnover = parameter(0.3 / T, nonnegative=True)
    _weight = 2.4 / 18.1
    # P00568, PMID 23416111. Alternative AK1 pairs compete with
    # adenylates on the same catalytic population. Assume symmetric
    # weights and unit equilibrium ratios in U, buffered Mg and the
    # original turnover. The relative occupancies are estimates.
    # Read the same substrates as the distinct NME kinase routes.
    cdp: Stock = reads_amount(U)
    ctp: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    utp: Stock = reads_amount(U)
    dtdp: Stock = reads_amount(U)
    dttp: Stock = reads_amount(U)
    datp: Stock = reads_amount(U)
    dcdp: Stock = reads_amount(U)
    dctp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    pair_scale = parameter(0.1, nonnegative=True)
    w_cdp = parameter(0.05, nonnegative=True)
    w_udp = parameter(0.05, nonnegative=True)
    w_dtdp = parameter(0.05, nonnegative=True)
    w_dadp = parameter(0.05, nonnegative=True)
    w_dcdp = parameter(0.05, nonnegative=True)
    w_gdp = parameter(0.05, nonnegative=True)
    _other = pair_scale * (
        w_cdp * (cdp * gtp + ctp * gdp)
        + w_udp * (udp * gtp + utp * gdp)
        + w_dtdp * (dtdp * gtp + dttp * gdp)
        + w_dadp * (ddi * gtp + datp * gdp)
        + w_dcdp * (dcdp * gtp + dctp * gdp)
        + w_gdp * (gdp * tri + gtp * di)
    )
    _scale = turnover * enzyme / (
        (2.4 * U + mono + _weight * deoxy) * (1 * U + tri) + di * (di + _weight * ddi)
        + _other
    )
    # RHEA:79859
    raise_cdp = cycle(
        rate=_scale * pair_scale * w_cdp * cdp * gtp,
        per_cycle=[move(1, cdp, ctp), move(1, gtp, gdp)], publish_extent=True,
    )
    return_cdp = cycle(
        rate=_scale * pair_scale * w_cdp * ctp * gdp,
        per_cycle=[move(1, ctp, cdp), move(1, gdp, gtp)], publish_extent=True,
    )
    # RHEA:79863
    raise_udp = cycle(
        rate=_scale * pair_scale * w_udp * udp * gtp,
        per_cycle=[move(1, udp, utp), move(1, gtp, gdp)], publish_extent=True,
    )
    return_udp = cycle(
        rate=_scale * pair_scale * w_udp * utp * gdp,
        per_cycle=[move(1, utp, udp), move(1, gdp, gtp)], publish_extent=True,
    )
    # RHEA:79867
    raise_dtdp = cycle(
        rate=_scale * pair_scale * w_dtdp * dtdp * gtp,
        per_cycle=[move(1, dtdp, dttp), move(1, gtp, gdp)], publish_extent=True,
    )
    return_dtdp = cycle(
        rate=_scale * pair_scale * w_dtdp * dttp * gdp,
        per_cycle=[move(1, dttp, dtdp), move(1, gdp, gtp)], publish_extent=True,
    )
    # RHEA:79871
    raise_dadp = cycle(
        rate=_scale * pair_scale * w_dadp * ddi * gtp,
        per_cycle=[move(1, ddi, datp), move(1, gtp, gdp)], publish_extent=True,
    )
    return_dadp = cycle(
        rate=_scale * pair_scale * w_dadp * datp * gdp,
        per_cycle=[move(1, datp, ddi), move(1, gdp, gtp)], publish_extent=True,
    )
    # RHEA:79875
    raise_dcdp = cycle(
        rate=_scale * pair_scale * w_dcdp * dcdp * gtp,
        per_cycle=[move(1, dcdp, dctp), move(1, gtp, gdp)], publish_extent=True,
    )
    return_dcdp = cycle(
        rate=_scale * pair_scale * w_dcdp * dctp * gdp,
        per_cycle=[move(1, dctp, dcdp), move(1, gdp, gtp)], publish_extent=True,
    )
    # RHEA:27686
    raise_gdp = cycle(
        rate=_scale * pair_scale * w_gdp * gdp * tri,
        per_cycle=[move(1, gdp, gtp), move(1, tri, di)], publish_extent=True,
    )
    return_gdp = cycle(
        rate=_scale * pair_scale * w_gdp * gtp * di,
        per_cycle=[move(1, gtp, gdp), move(1, di, tri)], publish_extent=True,
    )
    buffer = cycle(rate=_scale * mono * tri,
                   per_cycle=[spend(1, mono), spend(1, tri), form(2, di)], publish_extent=True)
    restore = cycle(rate=_scale * di * di,
                    per_cycle=[spend(2, di), form(1, mono), form(1, tri)], publish_extent=True)
    salvage = cycle(rate=_scale * _weight * deoxy * tri,
                    per_cycle=[move(1, deoxy, ddi), move(1, tri, di)], publish_extent=True)
    return_d = cycle(rate=_scale * _weight * ddi * di,
                     per_cycle=[move(1, ddi, deoxy), move(1, di, tri)], publish_extent=True)


active = cell.stock(cytosol, "active_ak1", U)
damp = cell.stock(cytosol, "damp", U)
reaction = DualAdenylateExchange(
    enzyme=active, mono=amp, deoxy=damp, di=adp_c, ddi=dadp, tri=atp_c,
    cdp=cdp, ctp=ctp, udp=udp, utp=utp, gdp=gdp, gtp=gtp,
    dtdp=dtdp, dttp=dttp, datp=datp, dcdp=dcdp, dctp=dctp,
)
# Newly supplied AK1 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_ak1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as ak1_location
from runs.nuclear_inventory import cell as ak1_inventory
from runs.contributions.l09_turnover import Access as ak1_access
ak1_unloaded = ak1_inventory.stock(ak1_location, "ak1_unloaded", U)
ak1_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    reaction, Access(pool=dadp).named("cytosolic_dadp_access"),
    synthesis(ak1_unloaded, 0.05 * U / T, source="Assume unit active site maintenance."),
    degradation(ak1_unloaded, ak1_retirement, source="Borrow AK6 20 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, damp: 0 * U}
start[ak1_unloaded] = 0 * U
parts = (*parts,
    ak1_access(pool=ak1_unloaded).named("bl_ak1_unloaded_access"),
    ak1_access(pool=active).named("bl_ak1_competent_access"),
)


# Methyl donor metabolism, translation of human AK1.
# Reviewed UniProtKB 2026_04 P00568, GO:0005829 cytosol (TAS). Human AK1 is a monomeric,
# magnesium-dependent adenylate kinase. Its reversible reaction converts AMP and ATP to two
# ADP (RHEA:12973, PMID 21080915). Consider the free chain before magnesium binding. Explain
# how ATP redistribution could affect methionine activation in either direction. Do not
# presume a fixed direction of exchange.
# Release only an unloaded AK1 monomer. The existing magnesium-dependent activation and
# retirement retain the metal balance. Forward adenylate exchange uses one ATP and one AMP to
# make two ADP. Reverse exchange can supply ATP to MAT2A, indirectly affecting SAM-limited
# H3K27 methylation in shared_cell.donor_limited().
# Human Protein Atlas hepatocytes, ENSG00000106992 at 11.5 nCPM. Assume one U of mature
# message per million normalized counts across the transcriptome. This is a relative scenario
# weight. It does not determine a protein concentration, isoform or steady replacement rate.
# Keep the initial protein stocks unchanged.
# RefSeq Select NM_000476.3 matches the reviewed length of 194 residues. Borrow 10 residues/s
# from human translation reporters (Morisaki et al., PMID 27313040). Assume 600 s/T. Each
# completed chain frees one shared ribosome. Start with mature message.
# Assume rapid cytosolic availability after translation.

from runs.processing_clients import translated_product as donor_translation
from runs.protein_turnover import Synthesis as DonorSupply

donor_previous, = (
    part for part in parts
    if isinstance(part, DonorSupply) and part.protein.key == ak1_unloaded.key
)
parts = tuple(part for part in parts if part is not donor_previous)

donor_entry, donor_decay, donor_ribosomes, donor_start = donor_translation(
    "ak1_donors_", 11.5 * U / 1_000_000, True,
    (600 * 10 / 194) / T, ak1_unloaded,
)
start.update(donor_start)
parts += (donor_entry, donor_decay, donor_ribosomes)
