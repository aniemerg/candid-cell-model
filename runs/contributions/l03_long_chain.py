"""Human-GEM MAR00757 supplies the C16 to C8 net carbon balance.
Resolve intermediates instead of duplicating the VLCAD and MCAD
steps. R-HSA-77285 and R-HSA-77310 support LCAD as a conditional
C14 and C12 route. Human-GEM MAR03121 and PMC6597861
(HepG2 palmitoyl-CoA activity and recombinant human LCAD,
25 micromolar C16 donor) motivate a C16 contribution. Use
the same dilute coefficient without inferring human isoform
fractions from those assays. Assume complete ETF transfer,
 with trifunctional protein replacing ECHS1 and
HADH at C14 and C16. Use bound FAD with ETF rather than a free
FADH2 pool. Ignore alternative chain-length preferences.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l03_acads as ref
from runs.contributions.l03_c10 import c10, sites
from runs.contributions.l03_slc25a20 import acyl_m, vlcad, enoyl as c16_enoyl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LcadEntry(ref.ETFReduction):
    source = "P28330. Borrow VLCAD demand for two one-electron ETF acceptors per FAD-loaded site."


class MyristateEntry(ref.ETFReduction):
    source = (
        "MAR05179. P49748 in the C14-C20 range of GeneReviews "
        "NBK6816. Use the same 0.2/(U² T) coefficient as C16 "
        "and the existing bound FAD and shared ETF redox pair."
    )


class LaurateEntry(ref.ETFReduction):
    source = (
        "MAR05095. Human P11310 accepts saturated C6-C12 chains "
        "with ETF as physiological acceptor (PMID 2251268). Assume "
        "a common MCAD dilute coefficient at C8 and C12, with "
        "bound FAD and no preference fitted at the upper limit."
    )


class LongHydroxyTransfer(Component):
    source = (
        "One HADHA site per assembled HADHB site. Borrow ECHS1 "
        "and HADH dilute rates for hydration and oxidation. Buffer "
        "water and protons. Resolve accessible 3S intermediates."
    )
    enzyme: Stock = reads_amount(U)
    enoyl: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    hydration = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    hydrate = cycle(rate=hydration * enzyme * enoyl,
                    per_cycle=[move(1, enoyl, hydroxy)], publish_extent=True)
    oxidize = cycle(rate=activity * enzyme * hydroxy * nad,
                    per_cycle=[move(1, hydroxy, keto), move(1, nad, nadh)], publish_extent=True)


class LaurateMiddle(ref.MediumChainOxidation):
    source = "R-HSA-77310. Assume equal C12 and C10 ECHS1 and HADH coefficients."


class LongSplit(ref.Thiolysis):
    source = "Use HADHB in the assembled tetramer. Borrow C10 rate. c8 and c6 denote input and output."


lcad = cell.stock(matrix, "active_lcad", U)
c14 = cell.stock(matrix, "tetradecanoyl_coa", U)
c12 = cell.stock(matrix, "dodecanoyl_coa", U)
c14_enoyl = cell.stock(matrix, "trans_2_tetradecenoyl_coa", U)
c12_enoyl = cell.stock(matrix, "trans_2_dodecenoyl_coa", U)
parts: tuple[Component, ...] = (
    # At zero conditional LCAD, VLCAD can now carry C16-derived
    # myristoyl through HADHA/B and MCAD can accept its C12 product.
    MyristateEntry(active=vlcad, donor=c14, enoyl=c14_enoyl,
                   oxidized=ref.oxidized, radical=ref.radical),
    Access(pool=c14).named("matrix_tetradecanoyl_access"),
    # With LCAD absent vary MCAD. One C12 entry competes with
    # reverse CPT2 and reduces two ETF before delivery to ECHS1.
    LaurateEntry(active=ref.mcad, donor=c12, enoyl=c12_enoyl,
                 oxidized=ref.oxidized, radical=ref.radical),
    synthesis(lcad, 0 * U / T, source="Conditional FAD-loaded LCAD pulse."),
    degradation(lcad, 0.05 / T, source="Borrow VLCAD lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (lcad, c14, c12, c14_enoyl, c12_enoyl)}
# Name the resolved intermediates so other modules draw on these pools
# instead of declaring parallel copies. l08_cact_intermediates takes the
# C16 pair for the reverse carnitine cycle.
hydroxyacyl: dict[int, Stock] = {}
oxoacyl: dict[int, Stock] = {}
for size, donor, enoyl, shorter in (
    (16, acyl_m, c16_enoyl, c14), (14, c14, c14_enoyl, c12), (12, c12, c12_enoyl, c10),
):
    hydroxy = cell.stock(matrix, f"hydroxy_c{size}_coa_3s", U)
    keto = cell.stock(matrix, f"oxo_c{size}_coa_3", U)
    hydroxyacyl[size], oxoacyl[size] = hydroxy, keto
    start.update({hydroxy: 0 * U, keto: 0 * U})
    parts += (LcadEntry(active=lcad, donor=donor, enoyl=enoyl, oxidized=ref.oxidized,
                            radical=ref.radical).named(f"lcad_c{size}"),)
    middle = (
        LongHydroxyTransfer(enzyme=sites, enoyl=enoyl, hydroxy=hydroxy,
                            keto=keto, nad=ref.nad, nadh=ref.nadh)
        if size > 12 else
        LaurateMiddle(hydratase=ref.echs1, enzyme=ref.hadh, enoyl=enoyl,
                      hydroxy=hydroxy, keto=keto, oxidized=ref.nad, reduced=ref.nadh)
    )
    parts += (
        middle.named(f"matrix_c{size}_middle"),
        LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=shorter, c2=ref.acetyl_coa).named(f"hadhb_c{size}"),
    )
# CPT2 esterification in l08_cact_intermediates now withdraws from the
# two C16 intermediates alongside HADHA oxidation and HADHB thiolysis,
# so this owner carries their shared allocation.
parts += (
    Access(pool=hydroxyacyl[16]).named("matrix_hydroxy_c16_coa_access"),
    Access(pool=oxoacyl[16]).named("matrix_oxo_c16_coa_access"),
)
# At equal CPT2 input vary LCAD. Its first reaction competes
# with reverse CPT2 and VLCAD and supplies the same HADHA pool. A complete C16 to C8 passage
# consumes four free CoA, yields four acetyl-CoA and four NADH
# and transfers eight electrons to ETF across four dehydrogenases.
