"""Matrix ETF transfers a finite pulse of reducing equivalents into respiratory Q.

Use preassembled active proteins fixed for the short pulse, as in l10_respiration.
This neglects import, turnover and cofactor loading during electron transfer.
Each synthetic encounter law is linear in the available carrier, lumping the
two sequential one-electron encounters per turnover. Choose 0.2/(U² T) so a
unit enzyme and a two-unit carrier pool process a fraction of the donor per T.
All initial quantities are synthetic. Bound FAD, AMP and buffered H+ are implicit.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import ubiquinol, ubiquinone
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ETFReduction(Component):
    source = (
        "R03 CPX-2731 Complex properties and GO:0005759, matrix ETFA:ETFB "
        "heterodimer, ECO:0000353 physical evidence. Human MCAD P11310 UniProt "
        "Function. PMID 2271671, octanoyl-CoA-reduced MCAD transfers electrons "
        "one at a time to two ETF molecules. PMID 7364759, pig mitochondrial "
        "kinetics support semiquinone formation. Borrow that intermediate "
        "without slower full reduction, no fitted kinetic constants."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    enoyl: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    radical: Stock = reads_amount(U)
    activity = parameter(0.2 / (U * U * T), nonnegative=True)
    accept = cycle(
        rate=activity * active * donor * oxidized,
        per_cycle=[spend(1, donor), spend(2, oxidized), form(1, enoyl), form(2, radical)],
        publish_extent=True,
    )


class ETFDehydrogenase(Component):
    source = (
        "R03 CPX-2731 Description links ETF via Q16134 to membrane Q. PMID "
        "14640977 measures human ETF-QO with quinone analogues. Assume net "
        "transfer from two ETF semiquinones to one Q, omitting internal redox "
        "states. Only downstream complex III adds gradient equivalents here."
    )
    active: Stock = reads_amount(U)
    radical: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    qh2: Stock = reads_amount(U)
    activity = parameter(0.2 / (U * U * T), nonnegative=True)
    deliver = cycle(
        rate=activity * active * radical * q,
        per_cycle=[spend(2, radical), spend(1, q), form(2, oxidized), form(1, qh2)],
        publish_extent=True,
    )


class QuinoneAccess(Component):
    source = "Assume a common mobile oxidized Q pool with synthetic turnover ceiling."
    available: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    sharing = share(available, capacity=capacity * available, grant=proportional)


mcad = cell.stock(matrix, "active_mcad", U)
etfdh = cell.stock(matrix, "active_etfdh", U)
octanoyl = cell.stock(matrix, "octanoyl_coa", U)
octenoyl = cell.stock(matrix, "trans_2_octenoyl_coa", U)
oxidized = cell.stock(matrix, "oxidized_etf", U)
radical = cell.stock(matrix, "etf_semiquinone", U)
acceptor = ETFReduction(
    active=mcad, donor=octanoyl, enoyl=octenoyl, oxidized=oxidized, radical=radical,
)
reductase = ETFDehydrogenase(
    active=etfdh, radical=radical, oxidized=oxidized, q=ubiquinone, qh2=ubiquinol,
)
access = QuinoneAccess(available=ubiquinone)
# Active MCAD is drawn by retirement in l07_acadm and by acetylation
# in l03_sirt3_mcad. One policy, here with the stock.
# RH-24052. Measured: non-dividing primary human hepatocyte ETFDH
# half-lives 483.947 and 480.115 h (Mathieson et al., PMID 29449567, row
# 1519, gene-level). Mean on a 10 min per T clock, about 2890 T, the
# longest in this set. l03_etfdh builds new holoenzyme from apo chains
# through FAD and cluster loading but nothing retired it, so the pool
# could only grow. The supply balances the 1 U start and absorbs any
# import route the apo cohort does not cover.
etfdh_loss = 0.693147 / (482.031 * 6 * T)
parts: tuple[Component, ...] = (
    access, acceptor, reductase, Access(pool=mcad).named("active_mcad_access"),
    Access(pool=etfdh).named("active_etfdh_access"),
    synthesis(etfdh, etfdh_loss * (1 * U), source="Balance 1 U holoenzyme at the measured loss."),
    degradation(etfdh, etfdh_loss, source="Measured hepatocyte half-life, PMID 29449567 row 1519."),
    # Every acyl-CoA dehydrogenase and matrix flavin dehydrogenase in this
    # cell reduces this pool: MCAD here, IVD, ACADS, ACAD8, ACADSB, the odd
    # chains, D2HGDH and the C5 alternatives of l03_pentanoyl_alternatives.
    # One published split for all of them, at the usual two pools per T.
    Access(pool=oxidized).named("l03b_oxidized_etf_access"),
)
# Start with fully oxidized ETF and no product in the tracked C8 cohort.
start: dict[Stock, Quantity] = {
    mcad: 1 * U, etfdh: 1 * U, octanoyl: 2 * U, octenoyl: 0 * U,
    oxidized: 2 * U, radical: 0 * U,
}
