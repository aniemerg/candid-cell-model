"""Human-GEM MAR03233, RHEA:47445. Track cis-9 oleoyl-CoA through
two cycles with retained n-9 geometry and explicit HADHA/B intermediates.
PMID 10832093 supports VLCAD for double bonds remote from the thioester.
PMID 11580910 human fibroblasts retain the first two passages in VLCAD
deficiency. This traces a possible contribution only. Omit bypass routes
and stop before the distinct cis-5 specificity becomes consequential.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref
from runs.contributions.l03_long_chain import LongHydroxyTransfer, LongSplit, sites
from runs.contributions.l03_slc25a20 import vlcad
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_oleoyl import acyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class OleateEntry(ref.ETFReduction):
    source = (
        "Use C16 saturated dilute demand and two ETF acceptors per "
        "VLCAD passage. Reuse shared FAD-loaded and assembled sites "
        "with no correction for the distal cis bond."
    )


c16 = cell.stock(matrix, "cis_7_hexadecenoyl_coa", U)
c14 = cell.stock(matrix, "cis_5_tetradecenoyl_coa", U)
parts: tuple[Component, ...] = (Access(pool=acyl).named("matrix_oleoyl_coa_access"),)
start: dict[Stock, Quantity] = {c16: 0 * U, c14: 0 * U}
for size, position, donor, shorter in ((18, 9, acyl, c16), (16, 7, c16, c14)):
    enoyl, hydroxy, keto = (
        cell.stock(matrix, f"{prefix}_cis_{position}_c{size}_coa", U)
        for prefix in ("trans_2", "hydroxy_3s", "oxo_3")
    )
    start.update({enoyl: 0 * U, hydroxy: 0 * U, keto: 0 * U})
    parts += (
        OleateEntry(active=vlcad, donor=donor, enoyl=enoyl, oxidized=ref.oxidized,
                    radical=ref.radical).named(f"vlcad_n9_c{size}"),
        LongHydroxyTransfer(enzyme=sites, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                            nad=ref.nad, nadh=ref.nadh).named(f"hadha_n9_c{size}"),
        LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=shorter,
                  c2=ref.acetyl_coa).named(f"hadhb_n9_c{size}"),
    )
# At fixed CPT2 delivery vary oxidized ETF. Full passage consumes two
# free CoA, four ETF equivalents and two NAD+, yielding C14:1 plus
# two acetyl-CoA for citrate synthase, four ETF radicals and two NADH.
