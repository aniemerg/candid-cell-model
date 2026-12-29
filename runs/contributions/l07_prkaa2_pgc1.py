"""An alpha2 AMPK trimer can prime the shared PGC-1alpha substrate.

OPM-P54646-Q9UBK2. PMID 17609368 supports direct AMPK modification
and PGC-1alpha promoter feedback in mouse muscle. Model the two
phosphates corresponding to mouse Thr177 and Ser538 without assigning
their order or extrapolating residue numbering. Select alpha2-beta2-
gamma1, without claiming specificity. Total liver PRKAA2 (PMID 35579278)
does not estimate active muscle trimer. Borrow rapid nuclear exchange
from l10_pgc1a. The alpha1 proxy retains its own parallel capacity.

At fixed acetylated PGC-1alpha and NAD vary alpha2 activation. Follow
SIRT1 consumption and MEF2D-dependent replenishment in l03_ppargc1a.
The first transfer leaves a single phosphate intermediate unavailable
for p38 and alpha1. The second enters the existing SIRT1 pool. Each
uses one ATP and returns one ADP without disassembling the kinase.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_gamma1 import active, atp_c, adp_c, amp
from runs.contributions.l10_pgc1a import acetyl, primed
from runs.nuclear_inventory import cell, nucleus


class AlphaTwoTransfer(Component):
    source = (
        "Borrow l10_pgc1a AMP response with gamma1 enhancement motivated "
        "by PMID 26542978. Assume 0.4/(U² T) for each transfer to match "
        "the 0.2/(U² T) lumped two-step mean waiting time at fixed inputs."
    )
    kinase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    k = parameter(0.4 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=k * kinase * atp * client * (1 + 9 * signal / (signal + 0.5 * U + atp)),
        per_cycle=[move(1, client, marked), move(1, atp, adp)], publish_extent=True,
    )


single = cell.stock(nucleus, "acetyl_ppargc1a_ampk_1p", U)
parts: tuple[Component, ...] = tuple(
    AlphaTwoTransfer(kinase=active, client=x, marked=y, atp=atp_c, adp=adp_c,
                     signal=amp).named(f"pgc1a_alpha2_{i}")
    for i, (x, y) in enumerate(((acetyl, single), (single, primed)))
)
start: dict[Stock, Quantity] = {single: 0 * U}
