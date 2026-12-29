"""Human-GEM MAR03233, RHEA:47445. Track cis-9 oleoyl-CoA through
two cycles with retained n-9 geometry and explicit HADHA/B intermediates.
PMID 10832093 supports VLCAD for double bonds remote from the thioester.
PMID 11580910 human fibroblasts retain the first two passages in VLCAD
deficiency. MAR03226, PMID 24158852 supports ACAD9 contribution to
oleate shortening in human fibroblasts with low VLCAD. MAR03230. The C14:1 acylcarnitine
readout motivates including C16 as well, without proving
the enzyme partition at each step. Relative contributions in intact cells unknown.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l03_slc25a32 import inside as fad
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


class AcadNineEntry(ref.ETFReduction):
    source = (
        "Q9H845. Borrow the same dilute ETF transfer coefficient "
        "as VLCAD per FAD-loaded site within ACAD9 dimers. "
        "Keep FAD bound during oxidation."
    )


class AcadNineCapture(Component):
    source = (
        "PMC8497999. ECSIT binding impairs ETF transfer and can "
        "displace FAD. Approximate one occupied interface per "
        "ACAD9 protomer and complete flavin release. Select a "
        "short assembly pulse with one T mean capture at unit "
        "ECSIT. No claim of complete complex I assembly."
    )
    holo: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=k * holo * partner,
                    per_cycle=[move(1, holo, complexed), spend(1, partner), form(1, released)],
                    publish_extent=True)


acad9 = cell.stock(matrix, "fad_loaded_acad9_sites", U)
ecsit = cell.stock(matrix, "matrix_ecsit", U)
bound = cell.stock(matrix, "acad9_ecsit_sites", U)
c16 = cell.stock(matrix, "cis_7_hexadecenoyl_coa", U)
c14 = cell.stock(matrix, "cis_5_tetradecenoyl_coa", U)
parts: tuple[Component, ...] = (Access(pool=acyl).named("matrix_oleoyl_coa_access"),)
start: dict[Stock, Quantity] = {c16: 0 * U, c14: 0 * U}
for size, position, donor, shorter in ((18, 9, acyl, c16), (16, 7, c16, c14)):
    enoyl, hydroxy, keto = (
        cell.stock(matrix, f"{prefix}_cis_{position}_c{size}_coa", U)
        for prefix in ("trans_2", "hydroxy_3s", "oxo_3")
    )
    if size == 18:
        c18_enoyl = enoyl
    else:
        c16_enoyl = enoyl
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
# Mathieson PMID 29449567 row 44, human hepatocyte half-lives
# 86.818 and 83.937 h. Borrow their mean for free holo sites at
# 10 min/T. Treat the optional ECSIT cohort as closed. Normalize
# supply to a minor 0.1 U baseline without assigning a tissue ratio.
loss = 0.693147 / (85.3775 * 6 * T)
parts += (
    AcadNineEntry(active=acad9, donor=acyl, enoyl=c18_enoyl, oxidized=ref.oxidized,
                  radical=ref.radical),
    # At fixed C18 entry vary the second ACAD9 coefficient.
    # One more ETF pair is required before HADHA receives C16.
    AcadNineEntry(active=acad9, donor=c16, enoyl=c16_enoyl, oxidized=ref.oxidized,
                  radical=ref.radical).named("acad9_cis7_c16"),
    Access(pool=c16).named("matrix_cis7_c16_access"),
    AcadNineCapture(holo=acad9, partner=ecsit, complexed=bound, released=fad),
    Access(pool=acad9).named("free_acad9_access"),
    synthesis(acad9, loss * (0.1 * U), source="Count supplied sites inclusive of FAD."),
    degradation(acad9, loss, source="Retire free sites with their flavin."),
)
# At low VLCAD vary ECSIT. Each captured site withholds an
# ACAD9 site and releases one FAD for SDHA or D2HGDH loading.
start.update({acad9: 0.1 * U, ecsit: 0 * U, bound: 0 * U})
